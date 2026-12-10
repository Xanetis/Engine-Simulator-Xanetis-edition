#include "../include/pipe_solver.h"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>

// Port of the workspace prototype pipesolve (Xan & Claude); see pipe_solver.h.

namespace {
    constexpr double Pi = 3.14159265358979323846;
    constexpr int FrictionOctaves = 26;
}

PipeSolver::PipeSolver() { /* void */ }
PipeSolver::~PipeSolver() { /* void */ }

void PipeSolver::initialize(const Parameters &params) {
    m_params = params;
    m_gamma = params.gamma;
    m_R = params.R;
    m_pAmb = params.ambientPressure;
    m_TAmb = params.ambientTemperature;
    m_diameter = params.diameter;
    m_area = Pi * m_diameter * m_diameter / 4;
    m_N = std::max(4, (int)std::lround(params.length / params.dx));
    m_dx = params.length / m_N;

    m_Q.assign(m_N + 4, toCons({ m_pAmb / (m_R * m_TAmb), 0, m_pAmb }));
    m_W.assign(m_N + 4, Prim{ 0, 0, 0 });
    m_WL = m_W; m_WR = m_W;
    m_F.assign(m_N + 4, Cons{ 0, 0, 0 });
    m_C.assign(m_N + 4, 0.0);
    m_mu.assign(m_N + 4, 1.8e-5);
    m_wValid = false;
    m_radY = m_radU = 0;
    m_steps = 0;
    m_sinceViscosity = 0;
    // Sections: per-cell area, diameter and losses; faces take the smaller neighbouring area
    // (a sudden expansion/contraction sits on a face).
    m_uniform = params.sections.empty();
    m_Ac.assign(m_N + 4, m_area); m_dCell.assign(m_N + 4, m_diameter);
    m_sigA.assign(m_N + 4, 0.0); m_sigL.assign(m_N + 4, 0.0); m_zeta.assign(m_N + 4, 0.0);
    m_uMean.assign(m_N + 4, 0.0);
    for (const Section &sec : params.sections) {
        for (int i = 0; i < m_N; ++i) {
            const double x = (i + 0.5) * m_dx;
            if (x < sec.x0 - sec.taper || x >= sec.x1 + sec.taper) continue;
            const int c = 2 + i;
            // Linear area transition over `taper` at each end (a sharp jump on the grid loses
            // energy: the Riemann solver sees a velocity jump it cannot represent).
            double w = 1.0;
            if (sec.taper > 0) {
                if (x < sec.x0 + sec.taper) w = std::max(0.0, std::min(1.0, (x - (sec.x0 - sec.taper)) / (2 * sec.taper)));
                else if (x > sec.x1 - sec.taper) w = std::max(0.0, std::min(1.0, ((sec.x1 + sec.taper) - x) / (2 * sec.taper)));
            }
            m_Ac[c] = m_area * std::max(0.05, 1.0 + w * (sec.areaRatio - 1.0));
            if (x < sec.x0 || x >= sec.x1) { m_dCell[c] = std::sqrt(4 * m_Ac[c] / Pi); continue; }
            m_dCell[c] = std::sqrt(4 * m_Ac[c] / Pi);
            m_sigA[c] += sec.acousticDamping;
            m_sigL[c] += sec.linearResistance;
            const double len = std::max(m_dx, sec.x1 - sec.x0);
            m_zeta[c] += sec.lossCoefficient * m_dx / len;      // spread over the section
        }
    }
    for (int c : { 0, 1 }) { m_Ac[c] = m_Ac[2]; m_dCell[c] = m_dCell[2]; }
    for (int c : { m_N + 2, m_N + 3 }) { m_Ac[c] = m_Ac[m_N + 1]; m_dCell[c] = m_dCell[m_N + 1]; }
    m_Af.assign(m_N + 4, m_area);
    for (int i = 0; i < m_N + 3; ++i) m_Af[i] = std::min(m_Ac[i], m_Ac[i + 1]);

    if (m_params.roughness >= 0) buildFrictionTable();
    updateViscosity();
    m_lastMaxSpeed = maxSignalSpeed();
}

PipeSolver::Cons PipeSolver::toCons(const Prim &w) const {
    return { w.r, w.r * w.u, w.p / (m_gamma - 1) + 0.5 * w.r * w.u * w.u };
}

PipeSolver::Prim PipeSolver::toPrim(const Cons &q) const {
    const double u = q.m / q.r;
    return { q.r, u, (m_gamma - 1) * (q.E - 0.5 * q.r * u * u) };
}

PipeSolver::Cons PipeSolver::flux(const Prim &w) const {
    const double E = w.p / (m_gamma - 1) + 0.5 * w.r * w.u * w.u;
    return { w.r * w.u, w.r * w.u * w.u + w.p, w.u * (E + w.p) };
}

double PipeSolver::soundSpeed(const Prim &w) const {
    return std::sqrt(m_gamma * w.p / w.r);
}

// HLLC (Toro), Davis wave speed estimates from the given sound speeds.
PipeSolver::Cons PipeSolver::hllc(const Prim &L, const Prim &R, double cL, double cR) const {
    const double SL = std::min(L.u - cL, R.u - cR);
    const double SR = std::max(L.u + cL, R.u + cR);
    if (SL >= 0) return flux(L);
    if (SR <= 0) return flux(R);
    const double Sm = (R.p - L.p + L.r * L.u * (SL - L.u) - R.r * R.u * (SR - R.u))
        / (L.r * (SL - L.u) - R.r * (SR - R.u));
    auto starFlux = [&](const Prim &W, double S) {
        const Cons q = toCons(W), F = flux(W);
        const double f = W.r * (S - W.u) / (S - Sm);
        const Cons qs = { f, f * Sm, f * (q.E / W.r + (Sm - W.u) * (Sm + W.p / (W.r * (S - W.u)))) };
        return Cons{ F.r + S * (qs.r - q.r), F.m + S * (qs.m - q.m), F.E + S * (qs.E - q.E) };
    };
    return (Sm >= 0) ? starFlux(L, SL) : starFlux(R, SR);
}

double PipeSolver::slope(double a, double b) const {
    if (a * b <= 0) return 0.0;
    if (!m_params.mcLimiter) return 2 * a * b / (a + b);                        // van Leer
    const double s = (a > 0) ? 1.0 : -1.0;                                       // MC
    return s * std::min(std::min(2 * std::abs(a), 2 * std::abs(b)), 0.5 * std::abs(a + b));
}

// f(Re) table indexed by the bits of Re: binary exponent 0..25 and the top 5 mantissa
// bits (32 points per octave), linear in the rest.
void PipeSolver::buildFrictionTable() {
    m_fTable.resize(FrictionOctaves * 32 + 1);
    const double k = std::pow(m_params.roughness / m_diameter / 3.7, 1.11);
    for (size_t i = 0; i < m_fTable.size(); ++i) {
        const double Re = std::ldexp(1.0 + (i % 32) / 32.0, (int)(i / 32));
        m_fTable[i] = (Re < 2300) ? 64 / Re : std::pow(-1.8 * std::log10(k + 6.9 / Re), -2);
    }
}

double PipeSolver::frictionFactor(double Re) const {
    if (!(Re > 1.0)) return m_fTable[0];
    uint64_t b; std::memcpy(&b, &Re, 8);
    const int e = (int)((b >> 52) & 0x7FF) - 1023;
    if (e >= FrictionOctaves) return m_fTable.back();
    const uint64_t m = b & ((1ull << 52) - 1);
    const int i = e * 32 + (int)(m >> 47);
    const double t = (double)(m & ((1ull << 47) - 1)) * (1.0 / (double)(1ull << 47));
    return m_fTable[i] * (1 - t) + m_fTable[i + 1] * t;
}

// Viscosity changes slowly (temperature); the Darcy factor follows the velocity every
// step. (A Darcy factor frozen between refreshes was unstable: a cell at rest got the
// huge laminar factor and applied it to gas that had started moving.)
void PipeSolver::updateViscosity() {
    for (int i = 2; i <= m_N + 1; ++i) {
        const Prim w = toPrim(m_Q[i]);
        const double T = w.p / (w.r * m_R);
        m_mu[i] = 1.716e-5 * (T * std::sqrt(T) / (273.15 * std::sqrt(273.15))) * (273.15 + 110.4) / (T + 110.4);
    }
}

void PipeSolver::headAverage(int cells, double &pressure, double &temperature) const {
    cells = std::max(1, std::min(cells, m_N));
    double p = 0, m = 0, e = 0;
    for (int i = 2; i < 2 + cells; ++i) {
        const Prim w = toPrim(m_Q[i]);
        p += w.p; m += w.r; e += w.p / (m_gamma - 1);
    }
    pressure = p / cells;
    temperature = (e * (m_gamma - 1)) / (m * m_R);   // mass-weighted
}

double PipeSolver::maxSignalSpeed() const {
    double s = 0;
    for (int i = 2; i <= m_N + 1; ++i) {
        const Prim w = toPrim(m_Q[i]);
        s = std::max(s, std::abs(w.u) + soundSpeed(w));
    }
    return s;
}

void PipeSolver::fillGhosts(double dt) {
    const int N = m_N;
    if (!m_wValid) {
        for (int i = 2; i <= N + 1; ++i) { m_W[i] = toPrim(m_Q[i]); m_C[i] = soundSpeed(m_W[i]); }
    }
    m_wValid = false;

    // Head end: closed wall.
    auto mirror = [](Prim w) { w.u = -w.u; return w; };
    m_W[1] = mirror(m_W[2]); m_W[0] = mirror(m_W[3]);

    // Outlet: unflanged open end (radiation impedance), solved with the arriving characteristic.
    const Prim &in = m_W[N + 1];
    const double rho0 = m_pAmb / (287.0 * m_TAmb), c0 = std::sqrt(1.4 * 287.0 * m_TAmb);
    const double z0 = rho0 * c0, zi = in.r * soundSpeed(in);
    const double R = m_params.radiationResistance;
    const double tau = 0.6133 * (m_diameter / 2) / c0;
    const double a = std::exp(-dt * R / tau);
    const double pPlus = 0.5 * ((in.p - m_pAmb) + zi * in.u);
    const double u = (2 * pPlus - z0 * a * (m_radY - R * m_radU)) / (z0 * a * R + zi);
    m_radY = a * (m_radY + R * (u - m_radU));
    m_radU = u;
    double pb = m_pAmb + z0 * m_radY;
    if (m_params.jetLoss && u < 0) pb -= 0.5 * rho0 * u * u;
    pb = std::max(pb, m_pFloor);
    const Prim g = (u >= 0)
        ? Prim{ in.r * std::pow(pb / in.p, 1 / m_gamma), u, pb }
        : Prim{ rho0 * std::pow(pb / m_pAmb, 1 / m_gamma), u, pb };
    m_W[N + 2] = g; m_W[N + 3] = g;

    for (int i : { 0, 1, N + 2, N + 3 }) m_C[i] = soundSpeed(m_W[i]);
}

double PipeSolver::step(double dt, double mdotIn, double hIn) {
    const int N = m_N;
    fillGhosts(dt);
    const double g = m_gamma, k = dt / (2 * m_dx);

    // MUSCL-Hancock: limited slopes, half-step evolution of the face values.
    for (int i = 1; i <= N + 2; ++i) {
        const Prim &w = m_W[i];
        const Prim d = {
            slope(w.r - m_W[i - 1].r, m_W[i + 1].r - w.r),
            slope(w.u - m_W[i - 1].u, m_W[i + 1].u - w.u),
            slope(w.p - m_W[i - 1].p, m_W[i + 1].p - w.p) };
        const Prim ev = {
            -k * (w.u * d.r + w.r * d.u),
            -k * (w.u * d.u + d.p / w.r),
            -k * (g * w.p * d.u + w.u * d.p) };
        m_WL[i] = { w.r - 0.5 * d.r + ev.r, w.u - 0.5 * d.u + ev.u, w.p - 0.5 * d.p + ev.p };
        m_WR[i] = { w.r + 0.5 * d.r + ev.r, w.u + 0.5 * d.u + ev.u, w.p + 0.5 * d.p + ev.p };
        if (m_WL[i].r <= 0 || m_WL[i].p <= 0 || m_WR[i].r <= 0 || m_WR[i].p <= 0) { m_WL[i] = w; m_WR[i] = w; }
    }
    for (int i = 1; i <= N + 1; ++i) m_F[i] = hllc(m_WR[i], m_WL[i + 1], m_C[i], m_C[i + 1]);
    m_F[1] = { 0, m_W[2].p, 0 };                                      // exact wall flux
    const double rhoUp = (m_F[N + 1].r >= 0) ? m_W[N + 1].r : m_W[N + 2].r;
    const double volumeFlux = m_F[N + 1].r * (m_uniform ? m_area : m_Af[N + 1]) / rhoUp;

    const double c = dt / m_dx;
    if (m_uniform) {
        for (int i = 2; i <= N + 1; ++i) {
            m_Q[i].r -= c * (m_F[i].r - m_F[i - 1].r);
            m_Q[i].m -= c * (m_F[i].m - m_F[i - 1].m);
            m_Q[i].E -= c * (m_F[i].E - m_F[i - 1].E);
        }
    }
    else {
        // Quasi-1D: fluxes through the face areas, plus the wall pressure force p dA/dx.
        for (int i = 2; i <= N + 1; ++i) {
            const double ci = c / m_Ac[i];
            const double aR = m_Af[i], aL = m_Af[i - 1];
            m_Q[i].r -= ci * (m_F[i].r * aR - m_F[i - 1].r * aL);
            m_Q[i].m -= ci * (m_F[i].m * aR - m_F[i - 1].m * aL - m_W[i].p * (aR - aL));
            m_Q[i].E -= ci * (m_F[i].E * aR - m_F[i - 1].E * aL);
        }
    }

    // Valve injection into the first cell; extraction from the head cells by mass,
    // at most half of their gas per step.
    if (mdotIn > 0) {
        const double v = (m_uniform ? m_area : m_Ac[2]) * m_dx;
        m_Q[2].r += mdotIn * dt / v;
        m_Q[2].E += mdotIn * hIn * dt / v;
    }
    else if (mdotIn < 0) {
        const int cells = std::max(1, std::min(m_extractCells, N));
        double mass = 0;
        for (int i = 2; i < 2 + cells; ++i) mass += m_Q[i].r * (m_uniform ? m_area : m_Ac[i]);
        mass *= m_dx;
        const double take = std::min(-mdotIn * dt, 0.5 * mass);
        const double f = take / mass;
        for (int i = 2; i < 2 + cells; ++i) {
            const Prim w = toPrim(m_Q[i]);
            const double h = (m_Q[i].E + w.p) / w.r;          // specific total enthalpy
            const double dr = f * m_Q[i].r;
            m_Q[i].r -= dr;
            m_Q[i].m -= f * m_Q[i].m;
            m_Q[i].E -= dr * h;
        }
    }

    // Wall friction (semi-implicit) and heat, positivity, signal speed: one pass.
    const bool perCell = m_params.roughness >= 0;
    const double cpv = cp(), kf = dt / (2 * m_diameter), kh = dt * 4 / m_diameter;
    double smax = 0;
    for (int i = 2; i <= N + 1; ++i) {
        m_Q[i].r = std::max(m_Q[i].r, 1e-6);
        Prim w = toPrim(m_Q[i]);
        const double T = w.p / (w.r * m_R);
        const double au = std::abs(w.u);
        if (m_uniform) {
            const double fD = perCell ? frictionFactor(w.r * au * m_diameter / m_mu[i]) : m_params.friction;
            m_Q[i].m /= 1 + kf * fD * au;
            m_Q[i].E += kh * (fD * 0.125 * w.r * cpv * au + m_params.heatFloor) * (m_params.wallTemperature - T);
        }
        else {
            const double d = m_dCell[i];
            const double fD = perCell ? frictionFactor(w.r * au * d / m_mu[i]) : m_params.friction;
            // Wall friction + section loss (both quadratic), linear resistance: semi-implicit.
            m_Q[i].m /= 1 + dt * (fD / (2 * d) * au + m_zeta[i] / (2 * m_dx) * au + m_sigL[i]);
            // Acoustic damping (packing): pulls u toward its local mean, leaves the mean flow.
            if (m_sigA[i] > 0) {
                const double u = m_Q[i].m / m_Q[i].r;
                const double un = (u + dt * m_sigA[i] * m_uMean[i]) / (1 + dt * m_sigA[i]);
                m_Q[i].m = m_Q[i].r * un;
                m_uMean[i] += (dt / (0.02 + dt)) * (un - m_uMean[i]);   // 20 ms local mean
            }
            m_Q[i].E += dt * 4 / d * (fD * 0.125 * w.r * cpv * au + m_params.heatFloor) * (m_params.wallTemperature - T);
        }
        w = toPrim(m_Q[i]);
        if (w.p < m_pFloor) { w.p = m_pFloor; m_Q[i] = toCons(w); }
        m_W[i] = w;
        m_C[i] = soundSpeed(w);
        smax = std::max(smax, std::abs(w.u) + m_C[i]);
    }
    m_lastMaxSpeed = smax;
    m_wValid = true;
    ++m_steps;
    return volumeFlux;
}

double PipeSolver::advance(double dt, double mdotIn, double hIn) {
    if (++m_sinceViscosity >= 2) { updateViscosity(); m_sinceViscosity = 0; }
    if (m_lastMaxSpeed <= 0) m_lastMaxSpeed = maxSignalSpeed();
    const double dtMax = m_params.cfl * m_dx / m_lastMaxSpeed;
    const int n = std::max(1, (int)std::ceil(dt / dtMax));
    const double h = dt / n;
    double vol = 0;
    for (int s = 0; s < n; ++s) vol += step(h, mdotIn, hIn) * h;
    return vol / dt;
}

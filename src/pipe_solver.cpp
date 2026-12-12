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
    m_baseDiameter = params.diameter;
    const double baseArea = Pi * m_baseDiameter * m_baseDiameter / 4;

    // Segments: plain pipe between the (sorted, non-overlapping) sections.
    struct Piece { double x0, x1; const Section *sec; };
    std::vector<Section> secs = params.sections;
    std::sort(secs.begin(), secs.end(), [](const Section &a, const Section &b) { return a.x0 < b.x0; });
    std::vector<Piece> pieces;
    double cursor = 0;
    for (const Section &s : secs) {
        const double x0 = std::max(cursor, std::min(s.x0, params.length));
        const double x1 = std::max(x0, std::min(s.x1, params.length));
        if (x1 - x0 < 1e-6) continue;
        if (x0 - cursor > 1e-6) pieces.push_back({ cursor, x0, nullptr });
        pieces.push_back({ x0, x1, &s });
        cursor = x1;
    }
    if (params.length - cursor > 1e-6 || pieces.empty()) pieces.push_back({ cursor, params.length, nullptr });

    m_seg.clear();
    m_seg.resize(pieces.size());
    for (size_t k = 0; k < pieces.size(); ++k) {
        Segment &s = m_seg[k];
        const double len = pieces[k].x1 - pieces[k].x0;
        s.x0 = pieces[k].x0;
        s.N = std::max(pieces.size() > 1 ? 3 : 4, (int)std::lround(len / params.dx));
        s.dx = len / s.N;
        const Section *sec = pieces[k].sec;
        s.area = baseArea * (sec ? std::max(0.05, sec->areaRatio) : 1.0);
        s.diameter = std::sqrt(4 * s.area / Pi);
        s.sigA = sec ? sec->acousticDamping : 0.0;
        s.sigL = sec ? sec->linearResistance : 0.0;
        s.zetaPerLength = sec ? sec->lossCoefficient / len : 0.0;
        s.Q.assign(s.N + 4, toCons({ m_pAmb / (m_R * m_TAmb), 0, m_pAmb }));
        s.W.assign(s.N + 4, Prim{ 0, 0, 0 });
        s.WL = s.W; s.WR = s.W;
        s.F.assign(s.N + 4, Cons{ 0, 0, 0 });
        s.C.assign(s.N + 4, 0.0);
        s.mu.assign(s.N + 4, 1.8e-5);
        s.uMean.assign(s.N + 4, 0.0);
        s.wValid = false;
    }

    m_radY = m_radU = 0;
    m_steps = 0;
    m_sinceViscosity = 0;
    if (m_params.roughness >= 0) buildFrictionTable();
    updateViscosity();
    m_lastMaxSpeed = maxSignalSpeed();
}

double PipeSolver::totalMass() const {
    double m = 0;
    for (const Segment &s : m_seg) for (int i = 2; i <= s.N + 1; ++i) m += s.Q[i].r * s.area * s.dx;
    return m;
}

double PipeSolver::totalEnergy() const {
    double e = 0;
    for (const Segment &s : m_seg) for (int i = 2; i <= s.N + 1; ++i) e += s.Q[i].E * s.area * s.dx;
    return e;
}

int PipeSolver::getCellCount() const {
    int n = 0;
    for (const Segment &s : m_seg) n += s.N;
    return n;
}

bool PipeSolver::locate(int i, int &segment, int &local) const {
    for (size_t k = 0; k < m_seg.size(); ++k) {
        if (i < m_seg[k].N) { segment = (int)k; local = i; return true; }
        i -= m_seg[k].N;
    }
    segment = (int)m_seg.size() - 1;
    local = m_seg.back().N - 1;
    return false;
}

PipeSolver::Prim PipeSolver::cell(int i) const {
    int k, l;
    locate(i, k, l);
    return toPrim(m_seg[k].Q[2 + l]);
}

void PipeSolver::setCell(int i, const Prim &w) {
    int k, l;
    if (!locate(i, k, l)) return;
    m_seg[k].Q[2 + l] = toCons(w);
    m_seg[k].wValid = false;
}

double PipeSolver::getCellArea(int i) const {
    int k, l;
    locate(i, k, l);
    return m_seg[k].area;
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
    const double k = std::pow(m_params.roughness / m_baseDiameter / 3.7, 1.11);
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
    for (Segment &s : m_seg) {
        for (int i = 2; i <= s.N + 1; ++i) {
            const Prim w = toPrim(s.Q[i]);
            const double T = w.p / (w.r * m_R);
            s.mu[i] = 1.716e-5 * (T * std::sqrt(T) / (273.15 * std::sqrt(273.15))) * (273.15 + 110.4) / (T + 110.4);
        }
    }
}

void PipeSolver::headAverage(int cells, double &pressure, double &temperature) const {
    const Segment &s = m_seg.front();
    cells = std::max(1, std::min(cells, s.N));
    double p = 0, m = 0, e = 0;
    for (int i = 2; i < 2 + cells; ++i) {
        const Prim w = toPrim(s.Q[i]);
        p += w.p; m += w.r; e += w.p / (m_gamma - 1);
    }
    pressure = p / cells;
    temperature = (e * (m_gamma - 1)) / (m * m_R);   // mass-weighted
}

double PipeSolver::maxSignalSpeed() const {
    double v = 0;
    for (const Segment &s : m_seg) {
        for (int i = 2; i <= s.N + 1; ++i) {
            const Prim w = toPrim(s.Q[i]);
            v = std::max(v, std::abs(w.u) + soundSpeed(w));
        }
    }
    return v;
}

void PipeSolver::refreshPrimitives(Segment &s) {
    if (!s.wValid) {
        for (int i = 2; i <= s.N + 1; ++i) { s.W[i] = toPrim(s.Q[i]); s.C[i] = soundSpeed(s.W[i]); }
    }
    s.wValid = false;
    s.leftSet = s.rightSet = false;
}

// Head end: closed wall (exact wall flux set in step()).
void PipeSolver::headBoundary(Segment &s) {
    auto mirror = [](Prim w) { w.u = -w.u; return w; };
    s.W[1] = mirror(s.W[2]); s.W[0] = mirror(s.W[3]);
}

// Outlet: unflanged open end (radiation impedance), solved with the arriving characteristic.
void PipeSolver::outletBoundary(Segment &s, double dt) {
    const int N = s.N;
    const Prim &in = s.W[N + 1];
    const double rho0 = m_pAmb / (287.0 * m_TAmb), c0 = std::sqrt(1.4 * 287.0 * m_TAmb);
    const double z0 = rho0 * c0, zi = in.r * soundSpeed(in);
    const double R = m_params.radiationResistance;
    const double tau = 0.6133 * (s.diameter / 2) / c0;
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
    s.W[N + 2] = g; s.W[N + 3] = g;
}

// Junction between the outlet end of a and the head end of b. Waves arriving from both
// sides: p_a = J_a - Z_a u_a, p_b = J_b + Z_b u_b (J = p +- Z u of the adjacent cells,
// Z = rho c); same mass flow (A_a u_a = A_b u_b); Bernoulli across the junction with the
// Borda-Carnot loss on an expansion and a small loss on a contraction:
//   p_a + rho u_a^2 / 2 = p_b + rho u_b^2 / 2 + loss (loss opposes the flow).
// Mass and energy go through exactly (one density, the upstream stagnation enthalpy).
// (Equal pressures without Bernoulli were fine acoustically but blew up at 100+ m/s.)
void PipeSolver::junction(Segment &a, Segment &b) {
    const Prim &L = a.W[a.N + 1];
    const Prim &R = b.W[2];
    const double ZL = L.r * a.C[a.N + 1], ZR = R.r * b.C[2];
    const double JL = L.p + ZL * L.u, JR = R.p - ZR * R.u;
    const double r = a.area / b.area;                       // u_b = r u_a
    const double rhoUp = 0.5 * (L.r + R.r);

    auto residual = [&](double u) {
        const double ub = r * u;
        const double pa = JL - ZL * u, pb = JR + ZR * ub;
        double loss;
        const double aSmall = std::min(a.area, b.area), aLarge = std::max(a.area, b.area);
        const bool fromSmall = (u >= 0) ? (a.area < b.area) : (b.area < a.area);
        const double uSmall = std::max(std::abs(u), std::abs(ub)), uLarge = std::min(std::abs(u), std::abs(ub));
        if (fromSmall) loss = 0.5 * rhoUp * (uSmall - uLarge) * (uSmall - uLarge);          // Borda-Carnot
        else loss = 0.25 * (1 - aSmall / aLarge) * rhoUp * uSmall * uSmall;              // contraction
        return (pa + 0.5 * rhoUp * u * u) - (pb + 0.5 * rhoUp * ub * ub) - ((u >= 0) ? loss : -loss);
    };

    // Start from the linear (acoustic) solution, then a few safeguarded secant steps.
    double u0 = (JL - JR) / (ZL + ZR * r);
    double f0 = residual(u0);
    double u1 = u0 * 0.9 + ((u0 == 0) ? 1e-3 : 0.0);
    double f1 = residual(u1);
    for (int it = 0; it < 8 && std::abs(f1) > 1e-6 * (1 + std::abs(JL)); ++it) {
        if (f1 == f0) break;
        double u2 = u1 - f1 * (u1 - u0) / (f1 - f0);
        // keep the step bounded (no wild jumps when the residual is flat)
        const double maxStep = 0.5 * (std::abs(u1) + 10.0);
        u2 = std::max(u1 - maxStep, std::min(u1 + maxStep, u2));
        u0 = u1; f0 = f1; u1 = u2; f1 = residual(u1);
    }
    const double uL = u1, uR = r * uL;
    const double pFloor = std::max(m_pFloor, 0.1 * std::min(L.p, R.p));
    const double pa = std::max(pFloor, JL - ZL * uL);
    const double pb = std::max(pFloor, JR + ZR * uR);

    double rho, h0;
    if (uL >= 0) {
        rho = L.r * std::pow(pa / L.p, 1 / m_gamma);
        h0 = m_gamma / (m_gamma - 1) * pa / rho + 0.5 * uL * uL;
    }
    else {
        rho = R.r * std::pow(pb / R.p, 1 / m_gamma);
        h0 = m_gamma / (m_gamma - 1) * pb / rho + 0.5 * uR * uR;
    }
    a.W[a.N + 2] = { rho, uL, pa }; a.W[a.N + 3] = a.W[a.N + 2];
    b.W[1] = { rho, uR, pb }; b.W[0] = b.W[1];
    a.rightFlux = { rho * uL, rho * uL * uL + pa, rho * uL * h0 };
    b.leftFlux = { rho * uR, rho * uR * uR + pb, rho * uR * h0 };
    a.rightSet = true;
    b.leftSet = true;
}

void PipeSolver::closedEnd(Segment &s, bool head) {
    auto mirror = [](Prim w) { w.u = -w.u; return w; };
    if (head) { s.W[1] = mirror(s.W[2]); s.W[0] = mirror(s.W[3]); }
    else { s.W[s.N + 2] = mirror(s.W[s.N + 1]); s.W[s.N + 3] = mirror(s.W[s.N]); }
}

void PipeSolver::prepareAdvance() {
    if (++m_sinceViscosity >= 2) { updateViscosity(); m_sinceViscosity = 0; }
    if (m_lastMaxSpeed <= 0) m_lastMaxSpeed = maxSignalSpeed();
}

double PipeSolver::maxStableDt() const {
    double minDx = m_seg.front().dx;
    for (const Segment &s : m_seg) minDx = std::min(minDx, s.dx);
    return m_params.cfl * minDx / std::max(1.0, m_lastMaxSpeed);
}

void PipeSolver::beginStep(double dt) {
    const size_t S = m_seg.size();
    for (Segment &s : m_seg) refreshPrimitives(s);
    if (m_params.head != End::External) closedEnd(m_seg.front(), true);   // inlet and dead end: wall
    for (size_t k = 0; k + 1 < S; ++k) junction(m_seg[k], m_seg[k + 1]);
    if (m_params.tail == End::Outlet) outletBoundary(m_seg.back(), dt);
    else if (m_params.tail == End::Closed) closedEnd(m_seg.back(), false);
}

PipeSolver::EndState PipeSolver::endState(bool head) const {
    const Segment &s = head ? m_seg.front() : m_seg.back();
    const int i = head ? 2 : s.N + 1;
    const Prim &w = s.W[i];
    return { w.r, w.p, head ? -w.u : w.u, s.C[i], s.area };
}

void PipeSolver::setEnd(bool head, const Prim &ghost, const Cons &flux) {
    Segment &s = head ? m_seg.front() : m_seg.back();
    if (head) { s.W[1] = ghost; s.W[0] = ghost; s.leftFlux = flux; s.leftSet = true; }
    else { s.W[s.N + 2] = ghost; s.W[s.N + 3] = ghost; s.rightFlux = flux; s.rightSet = true; }
}

double PipeSolver::step(double dt, double mdotIn, double hIn) {
    beginStep(dt);
    return finishStep(dt, mdotIn, hIn);
}

double PipeSolver::finishStep(double dt, double mdotIn, double hIn) {
    const size_t S = m_seg.size();
    for (Segment &s : m_seg) for (int i : { 0, 1, s.N + 2, s.N + 3 }) s.C[i] = soundSpeed(s.W[i]);

    const double g = m_gamma;
    double volumeFlux = 0;
    for (size_t k = 0; k < S; ++k) {
        Segment &s = m_seg[k];
        const int N = s.N;
        const double kk = dt / (2 * s.dx);
        // MUSCL-Hancock: limited slopes, half-step evolution of the face values.
        for (int i = 1; i <= N + 2; ++i) {
            const Prim &w = s.W[i];
            const Prim d = {
                slope(w.r - s.W[i - 1].r, s.W[i + 1].r - w.r),
                slope(w.u - s.W[i - 1].u, s.W[i + 1].u - w.u),
                slope(w.p - s.W[i - 1].p, s.W[i + 1].p - w.p) };
            const Prim ev = {
                -kk * (w.u * d.r + w.r * d.u),
                -kk * (w.u * d.u + d.p / w.r),
                -kk * (g * w.p * d.u + w.u * d.p) };
            s.WL[i] = { w.r - 0.5 * d.r + ev.r, w.u - 0.5 * d.u + ev.u, w.p - 0.5 * d.p + ev.p };
            s.WR[i] = { w.r + 0.5 * d.r + ev.r, w.u + 0.5 * d.u + ev.u, w.p + 0.5 * d.p + ev.p };
            if (s.WL[i].r <= 0 || s.WL[i].p <= 0 || s.WR[i].r <= 0 || s.WR[i].p <= 0) { s.WL[i] = w; s.WR[i] = w; }
        }
        for (int i = 1; i <= N + 1; ++i) s.F[i] = hllc(s.WR[i], s.WL[i + 1], s.C[i], s.C[i + 1]);
        if (k == 0 && m_params.head != End::External) s.F[1] = { 0, s.W[2].p, 0 };   // wall flux at the head
        else if (s.leftSet) s.F[1] = s.leftFlux;
        if (k + 1 == S && m_params.tail == End::Closed) s.F[N + 1] = { 0, s.W[N + 1].p, 0 };
        else if (s.rightSet) s.F[N + 1] = s.rightFlux;
        if (k + 1 == S && m_params.tail == End::Outlet) {
            const double rhoUp = (s.F[N + 1].r >= 0) ? s.W[N + 1].r : s.W[N + 2].r;
            volumeFlux = s.F[N + 1].r * s.area / rhoUp;
            m_outMass += s.F[N + 1].r * s.area * dt;
            m_outEnergy += s.F[N + 1].E * s.area * dt;
        }
        const double c = dt / s.dx;
        for (int i = 2; i <= N + 1; ++i) {
            s.Q[i].r -= c * (s.F[i].r - s.F[i - 1].r);
            s.Q[i].m -= c * (s.F[i].m - s.F[i - 1].m);
            s.Q[i].E -= c * (s.F[i].E - s.F[i - 1].E);
        }
    }

    // Valve injection into the first cell; extraction from the head cells by mass,
    // at most half of their gas per step.
    Segment &h = m_seg.front();
    if (m_params.head != End::Inlet) mdotIn = 0;
    if (mdotIn > 0) {
        const double v = h.area * h.dx;
        h.Q[2].r += mdotIn * dt / v;
        h.Q[2].E += mdotIn * hIn * dt / v;
    }
    else if (mdotIn < 0) {
        const int cells = std::max(1, std::min(m_extractCells, h.N));
        double mass = 0;
        for (int i = 2; i < 2 + cells; ++i) mass += h.Q[i].r;
        mass *= h.area * h.dx;
        const double take = std::min(-mdotIn * dt, 0.5 * mass);
        const double f = take / mass;
        for (int i = 2; i < 2 + cells; ++i) {
            const Prim w = toPrim(h.Q[i]);
            const double hh = (h.Q[i].E + w.p) / w.r;          // specific total enthalpy
            const double dr = f * h.Q[i].r;
            h.Q[i].r -= dr;
            h.Q[i].m -= f * h.Q[i].m;
            h.Q[i].E -= dr * hh;
        }
    }

    // Wall friction (semi-implicit) and heat, section losses, positivity, signal speed.
    const bool perCell = m_params.roughness >= 0;
    const double cpv = cp();
    double smax = 0;
    for (Segment &s : m_seg) {
        const double d = s.diameter, kf = dt / (2 * d), kh = dt * 4 / d;
        const bool extra = s.sigA > 0 || s.sigL > 0 || s.zetaPerLength > 0;
        for (int i = 2; i <= s.N + 1; ++i) {
            s.Q[i].r = std::max(s.Q[i].r, 1e-6);
            Prim w = toPrim(s.Q[i]);
            const double T = w.p / (w.r * m_R);
            const double au = std::abs(w.u);
            const double fD = perCell ? frictionFactor(w.r * au * d / s.mu[i]) : m_params.friction;
            if (!extra) {
                s.Q[i].m /= 1 + kf * fD * au;
            }
            else {
                // Wall friction + section loss (quadratic) and linear resistance.
                s.Q[i].m /= 1 + dt * (fD / (2 * d) * au + 0.5 * s.zetaPerLength * au + s.sigL);
                if (s.sigA > 0) {
                    // Packing: pulls u toward its local mean, leaves the mean flow.
                    const double u = s.Q[i].m / s.Q[i].r;
                    const double un = (u + dt * s.sigA * s.uMean[i]) / (1 + dt * s.sigA);
                    s.Q[i].m = s.Q[i].r * un;
                    s.uMean[i] += (dt / (0.02 + dt)) * (un - s.uMean[i]);   // 20 ms local mean
                }
            }
            s.Q[i].E += kh * (fD * 0.125 * w.r * cpv * au + m_params.heatFloor) * (m_params.wallTemperature - T);
            w = toPrim(s.Q[i]);
            if (w.p < m_pFloor) { w.p = m_pFloor; s.Q[i] = toCons(w); }
            s.W[i] = w;
            s.C[i] = soundSpeed(w);
            smax = std::max(smax, std::abs(w.u) + s.C[i]);
        }
        s.wValid = true;
    }
    m_lastMaxSpeed = smax;
    ++m_steps;
    return volumeFlux;
}

double PipeSolver::advance(double dt, double mdotIn, double hIn) {
    prepareAdvance();
    const double dtMax = maxStableDt();
    const int n = std::max(1, (int)std::ceil(dt / dtMax));
    const double h = dt / n;
    double vol = 0;
    for (int s = 0; s < n; ++s) vol += step(h, mdotIn, hIn) * h;
    return vol / dt;
}

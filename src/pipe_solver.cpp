#include "../include/pipe_solver.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <cstdlib>
#include <immintrin.h>
#include <intrin.h>

// Port of the workspace prototype pipesolve (Xan & Claude); see pipe_solver.h.

namespace {
    // Flush-to-zero / denormals-are-zero while a single-precision kernel runs (tiny velocities and
    // momenta of quiet cells fall below 1e-38 in float and denormal arithmetic is very slow);
    // the previous MXCSR is restored on exit, so double code elsewhere is not affected.
    struct FtzScope {
        unsigned int saved;
        FtzScope() : saved(_mm_getcsr()) { _mm_setcsr(saved | 0x8040); }
        ~FtzScope() { _mm_setcsr(saved); }
    };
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
        s.mu.assign(s.N + 4, 1.0 / 1.8e-5);          // stores 1 / viscosity
        s.IR.assign(s.N + 4, 0.0);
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
    if (!m_params.mcLimiter) return (a * b <= 0) ? 0.0 : 2 * a * b / (a + b);   // van Leer
    // MC, written without branches (select instead of jumps).
    const double m = std::min(std::min(2 * std::abs(a), 2 * std::abs(b)), 0.5 * std::abs(a + b));
    return (a * b > 0) ? std::copysign(m, a) : 0.0;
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
    m_fTableF.assign(m_fTable.begin(), m_fTable.end());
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
            s.mu[i] = (T + 110.4) / (1.716e-5 * (T * std::sqrt(T) / (273.15 * std::sqrt(273.15))) * (273.15 + 110.4));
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
        for (int i = 2; i <= s.N + 1; ++i) { s.W[i] = toPrim(s.Q[i]); s.C[i] = soundSpeed(s.W[i]); s.IR[i] = 1.0 / s.W[i].r; }
        s.fValid = false;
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

bool PipeSolver::s_stageProf = false;

bool PipeSolver::cpuHasAvx2() {
    int r[4];
    __cpuid(r, 0);
    if (r[0] < 7) return false;
    __cpuid(r, 1);
    const bool osxsave = (r[2] & (1 << 27)) != 0, avx = (r[2] & (1 << 28)) != 0;
    if (!osxsave || !avx) return false;
    if ((_xgetbv(0) & 6) != 6) return false;           // OS saves the YMM state
    __cpuidex(r, 7, 0);
    return (r[1] & (1 << 5)) != 0;                     // AVX2
}

bool PipeSolver::s_simd = PipeSolver::cpuHasAvx2();

// Friction, heat, primitives and sound speed for interior cells from i0 on, 4 at a time (plain
// segments, per-cell friction). Mirrors the scalar loop in finishStep() bit for bit, including the
// friction-table lookup (frictionFactor) done with 64-bit integer ops and a gather. Returns the first
// cell not done (the scalar loop finishes the rest).
int PipeSolver::frictionSimd(Segment &s, double dt, int i0, double &smax) {
    const int last = s.N + 1;
    const double d = s.diameter, kf = dt / (2 * d), kh = dt * 4 / d;
    const double gm1 = m_gamma - 1, invRgas = 1.0 / m_R;
    const double Tw = m_params.wallTemperature, hf = m_params.heatFloor, cpv = cp();
    const __m256d vgm1 = _mm256_set1_pd(gm1), vinvR = _mm256_set1_pd(invRgas), half = _mm256_set1_pd(0.5);
    const __m256d one = _mm256_set1_pd(1.0), vd = _mm256_set1_pd(d), vkf = _mm256_set1_pd(kf), vkh = _mm256_set1_pd(kh);
    const __m256d c0125 = _mm256_set1_pd(0.125), vcp = _mm256_set1_pd(cpv), vhf = _mm256_set1_pd(hf), vTw = _mm256_set1_pd(Tw);
    const __m256d vg = _mm256_set1_pd(m_gamma), vfloor = _mm256_set1_pd(m_pFloor), rmin = _mm256_set1_pd(1e-6);
    const __m256d sign = _mm256_set1_pd(-0.0);
    const double *tab = m_fTable.data();
    const long long tabLast = (long long)m_fTable.size() - 2;
    const __m256d tab0 = _mm256_set1_pd(m_fTable.front()), tabBack = _mm256_set1_pd(m_fTable.back());
    const __m256i mask11 = _mm256_set1_epi64x(0x7FF), bias = _mm256_set1_epi64x(1023);
    const __m256i mant = _mm256_set1_epi64x((1ll << 52) - 1), low47 = _mm256_set1_epi64x((1ll << 47) - 1);
    const __m256i octs = _mm256_set1_epi64x(FrictionOctaves - 1), zeroI = _mm256_setzero_si256();
    const __m256i lastI = _mm256_set1_epi64x(tabLast), magic = _mm256_set1_epi64x(0x4330000000000000ll);
    const __m256d two52 = _mm256_set1_pd(4503599627370496.0), inv47 = _mm256_set1_pd(1.0 / (double)(1ull << 47));
    __m256d vmax = _mm256_set1_pd(smax);
    int i = i0;
    for (; i + 3 <= last; i += 4) {
        Cons *q = &s.Q[i];
        __m256d r = _mm256_set_pd(q[3].r, q[2].r, q[1].r, q[0].r);
        __m256d m = _mm256_set_pd(q[3].m, q[2].m, q[1].m, q[0].m);
        __m256d E = _mm256_set_pd(q[3].E, q[2].E, q[1].E, q[0].E);
        r = _mm256_blendv_pd(r, rmin, _mm256_cmp_pd(r, rmin, _CMP_LT_OQ));                // std::max(r, 1e-6)
        const __m256d ir = _mm256_div_pd(one, r);
        const __m256d u0 = _mm256_mul_pd(m, ir);
        const __m256d T = _mm256_mul_pd(_mm256_mul_pd(_mm256_mul_pd(vgm1, _mm256_sub_pd(E, _mm256_mul_pd(_mm256_mul_pd(half, m), u0))), ir), vinvR);
        const __m256d au = _mm256_andnot_pd(sign, u0);
        // frictionFactor(r * au * d * mu)
        const __m256d Re = _mm256_mul_pd(_mm256_mul_pd(_mm256_mul_pd(r, au), vd), _mm256_loadu_pd(&s.mu[i]));
        const __m256d low = _mm256_cmp_pd(Re, one, _CMP_NGT_UQ);                               // !(Re > 1)
        const __m256i bits = _mm256_castpd_si256(Re);
        const __m256i e = _mm256_sub_epi64(_mm256_and_si256(_mm256_srli_epi64(bits, 52), mask11), bias);
        const __m256d high = _mm256_castsi256_pd(_mm256_cmpgt_epi64(e, octs));                // e >= FrictionOctaves
        const __m256i mb = _mm256_and_si256(bits, mant);
        __m256i idx = _mm256_add_epi64(_mm256_slli_epi64(e, 5), _mm256_srli_epi64(mb, 47));
        idx = _mm256_blendv_epi8(idx, zeroI, _mm256_cmpgt_epi64(zeroI, idx));
        idx = _mm256_blendv_epi8(idx, lastI, _mm256_cmpgt_epi64(idx, lastI));
        const __m256d t = _mm256_mul_pd(_mm256_sub_pd(_mm256_castsi256_pd(_mm256_or_si256(_mm256_and_si256(mb, low47), magic)), two52), inv47);
        const __m256d f0 = _mm256_i64gather_pd(tab, idx, 8), f1 = _mm256_i64gather_pd(tab + 1, idx, 8);
        __m256d fD = _mm256_add_pd(_mm256_mul_pd(f0, _mm256_sub_pd(one, t)), _mm256_mul_pd(f1, t));
        fD = _mm256_blendv_pd(fD, tabBack, high);
        fD = _mm256_blendv_pd(fD, tab0, low);
        m = _mm256_div_pd(m, _mm256_add_pd(one, _mm256_mul_pd(_mm256_mul_pd(vkf, fD), au)));
        const __m256d heat = _mm256_add_pd(_mm256_mul_pd(_mm256_mul_pd(_mm256_mul_pd(_mm256_mul_pd(fD, c0125), r), vcp), au), vhf);
        E = _mm256_add_pd(E, _mm256_mul_pd(_mm256_mul_pd(vkh, heat), _mm256_sub_pd(vTw, T)));
        const __m256d u = _mm256_mul_pd(m, ir);
        __m256d p = _mm256_mul_pd(vgm1, _mm256_sub_pd(E, _mm256_mul_pd(_mm256_mul_pd(half, m), u)));
        const __m256d fl = _mm256_cmp_pd(p, vfloor, _CMP_LT_OQ);
        p = _mm256_blendv_pd(p, vfloor, fl);
        // floored cells: q = toCons(w) -> m = r u, E = p / (g - 1) + 0.5 r u u
        m = _mm256_blendv_pd(m, _mm256_mul_pd(r, u), fl);
        E = _mm256_blendv_pd(E, _mm256_add_pd(_mm256_div_pd(p, vgm1), _mm256_mul_pd(_mm256_mul_pd(_mm256_mul_pd(half, r), u), u)), fl);
        const __m256d c = _mm256_sqrt_pd(_mm256_mul_pd(_mm256_mul_pd(vg, p), ir));
        vmax = _mm256_max_pd(vmax, _mm256_add_pd(_mm256_andnot_pd(sign, u), c));
        alignas(32) double ar[4], am[4], aE[4], au_[4], ap[4], air[4], ac[4];
        _mm256_store_pd(ar, r); _mm256_store_pd(am, m); _mm256_store_pd(aE, E); _mm256_store_pd(au_, u);
        _mm256_store_pd(ap, p); _mm256_store_pd(air, ir); _mm256_store_pd(ac, c);
        for (int j = 0; j < 4; ++j) {
            q[j] = { ar[j], am[j], aE[j] };
            s.W[i + j] = { ar[j], au_[j], ap[j] };
            s.IR[i + j] = air[j];
            s.C[i + j] = ac[j];
        }
    }
    alignas(32) double mx[4];
    _mm256_store_pd(mx, vmax);
    smax = std::max(std::max(mx[0], mx[1]), std::max(mx[2], mx[3]));
    return i;
}

// Faces 1..N+2 (reconstruction) and fluxes 1..N+1 of one segment, 4 at a time. Every operation
// mirrors the scalar code (slope(), the MUSCL-Hancock block and hllc()) in the same order, so the
// results are the same bit for bit; branches become selects.
void PipeSolver::reconstructAndFluxSimd(Segment &s, double kk) {
    const int N = s.N, n = N + 4;
    for (std::vector<double> *v : { &m_sr, &m_su, &m_sp, &m_sc, &m_sir, &m_lr, &m_lu, &m_lp, &m_rr, &m_ru, &m_rp }) {
        if ((int)v->size() < n + 4) v->resize(n + 4);
    }
    double *R = m_sr.data(), *U = m_su.data(), *P = m_sp.data(), *Cc = m_sc.data(), *IRv = m_sir.data();
    for (int i = 0; i < n; ++i) {
        const Prim &w = s.W[i];
        R[i] = w.r; U[i] = w.u; P[i] = w.p; Cc[i] = s.C[i];
        IRv[i] = (s.IR[i] > 0) ? s.IR[i] : 1.0 / w.r;
    }
    double *LR = m_lr.data(), *LU = m_lu.data(), *LP = m_lp.data();
    double *RR = m_rr.data(), *RU = m_ru.data(), *RP = m_rp.data();
    const double g = m_gamma, gm1 = m_gamma - 1;

    const __m256d sign = _mm256_set1_pd(-0.0), zero = _mm256_setzero_pd();
    const __m256d two = _mm256_set1_pd(2.0), half = _mm256_set1_pd(0.5);
    const __m256d nkk = _mm256_set1_pd(-kk), vg = _mm256_set1_pd(g), vgm1 = _mm256_set1_pd(gm1);
    auto vabs = [&](__m256d x) { return _mm256_andnot_pd(sign, x); };
    auto vslope = [&](__m256d a, __m256d b) {
        const __m256d m = _mm256_min_pd(_mm256_min_pd(_mm256_mul_pd(two, vabs(a)), _mm256_mul_pd(two, vabs(b))),
            _mm256_mul_pd(half, vabs(_mm256_add_pd(a, b))));
        const __m256d cs = _mm256_or_pd(_mm256_andnot_pd(sign, m), _mm256_and_pd(sign, a));
        return _mm256_and_pd(_mm256_cmp_pd(_mm256_mul_pd(a, b), zero, _CMP_GT_OQ), cs);
    };
    auto sslope = [&](double a, double b) {
        const double m = std::min(std::min(2 * std::abs(a), 2 * std::abs(b)), 0.5 * std::abs(a + b));
        return (a * b > 0) ? std::copysign(m, a) : 0.0;
    };

    // Reconstruction, i = 1..N+2.
    int i = 1;
    for (; i + 3 <= N + 2; i += 4) {
        const __m256d r = _mm256_loadu_pd(R + i), u = _mm256_loadu_pd(U + i), p = _mm256_loadu_pd(P + i);
        const __m256d dr = vslope(_mm256_sub_pd(r, _mm256_loadu_pd(R + i - 1)), _mm256_sub_pd(_mm256_loadu_pd(R + i + 1), r));
        const __m256d du = vslope(_mm256_sub_pd(u, _mm256_loadu_pd(U + i - 1)), _mm256_sub_pd(_mm256_loadu_pd(U + i + 1), u));
        const __m256d dp = vslope(_mm256_sub_pd(p, _mm256_loadu_pd(P + i - 1)), _mm256_sub_pd(_mm256_loadu_pd(P + i + 1), p));
        const __m256d irw = _mm256_loadu_pd(IRv + i);
        const __m256d evr = _mm256_mul_pd(nkk, _mm256_add_pd(_mm256_mul_pd(u, dr), _mm256_mul_pd(r, du)));
        const __m256d evu = _mm256_mul_pd(nkk, _mm256_add_pd(_mm256_mul_pd(u, du), _mm256_mul_pd(dp, irw)));
        const __m256d evp = _mm256_mul_pd(nkk, _mm256_add_pd(_mm256_mul_pd(_mm256_mul_pd(vg, p), du), _mm256_mul_pd(u, dp)));
        __m256d lr = _mm256_add_pd(_mm256_sub_pd(r, _mm256_mul_pd(half, dr)), evr);
        __m256d lu = _mm256_add_pd(_mm256_sub_pd(u, _mm256_mul_pd(half, du)), evu);
        __m256d lp = _mm256_add_pd(_mm256_sub_pd(p, _mm256_mul_pd(half, dp)), evp);
        __m256d rr = _mm256_add_pd(_mm256_add_pd(r, _mm256_mul_pd(half, dr)), evr);
        __m256d ru = _mm256_add_pd(_mm256_add_pd(u, _mm256_mul_pd(half, du)), evu);
        __m256d rp = _mm256_add_pd(_mm256_add_pd(p, _mm256_mul_pd(half, dp)), evp);
        const __m256d bad = _mm256_or_pd(_mm256_or_pd(_mm256_cmp_pd(lr, zero, _CMP_LE_OQ), _mm256_cmp_pd(lp, zero, _CMP_LE_OQ)),
            _mm256_or_pd(_mm256_cmp_pd(rr, zero, _CMP_LE_OQ), _mm256_cmp_pd(rp, zero, _CMP_LE_OQ)));
        lr = _mm256_blendv_pd(lr, r, bad); lu = _mm256_blendv_pd(lu, u, bad); lp = _mm256_blendv_pd(lp, p, bad);
        rr = _mm256_blendv_pd(rr, r, bad); ru = _mm256_blendv_pd(ru, u, bad); rp = _mm256_blendv_pd(rp, p, bad);
        _mm256_storeu_pd(LR + i, lr); _mm256_storeu_pd(LU + i, lu); _mm256_storeu_pd(LP + i, lp);
        _mm256_storeu_pd(RR + i, rr); _mm256_storeu_pd(RU + i, ru); _mm256_storeu_pd(RP + i, rp);
    }
    for (; i <= N + 2; ++i) {
        const double r = R[i], u = U[i], p = P[i];
        const double dr = sslope(r - R[i - 1], R[i + 1] - r), du = sslope(u - U[i - 1], U[i + 1] - u), dp = sslope(p - P[i - 1], P[i + 1] - p);
        const double irw = IRv[i];
        const double evr = -kk * (u * dr + r * du), evu = -kk * (u * du + dp * irw), evp = -kk * (g * p * du + u * dp);
        LR[i] = r - 0.5 * dr + evr; LU[i] = u - 0.5 * du + evu; LP[i] = p - 0.5 * dp + evp;
        RR[i] = r + 0.5 * dr + evr; RU[i] = u + 0.5 * du + evu; RP[i] = p + 0.5 * dp + evp;
        if (LR[i] <= 0 || LP[i] <= 0 || RR[i] <= 0 || RP[i] <= 0) { LR[i] = RR[i] = r; LU[i] = RU[i] = u; LP[i] = RP[i] = p; }
    }

    // HLLC fluxes, face i between the right state of cell i and the left state of cell i+1.
    auto vflux = [&](__m256d r, __m256d u, __m256d p, __m256d &fr, __m256d &fm, __m256d &fe, __m256d &E) {
        E = _mm256_add_pd(_mm256_div_pd(p, vgm1), _mm256_mul_pd(_mm256_mul_pd(_mm256_mul_pd(half, r), u), u));
        const __m256d ru = _mm256_mul_pd(r, u);
        fr = ru;
        fm = _mm256_add_pd(_mm256_mul_pd(ru, u), p);
        fe = _mm256_mul_pd(u, _mm256_add_pd(E, p));
    };
    i = 1;
    for (; i + 3 <= N + 1; i += 4) {
        const __m256d Lr = _mm256_loadu_pd(RR + i), Lu = _mm256_loadu_pd(RU + i), Lp = _mm256_loadu_pd(RP + i);
        const __m256d Rr = _mm256_loadu_pd(LR + i + 1), Ru = _mm256_loadu_pd(LU + i + 1), Rp = _mm256_loadu_pd(LP + i + 1);
        const __m256d cL = _mm256_loadu_pd(Cc + i), cR = _mm256_loadu_pd(Cc + i + 1);
        const __m256d a1 = _mm256_sub_pd(Lu, cL), b1 = _mm256_sub_pd(Ru, cR);
        const __m256d SL = _mm256_blendv_pd(a1, b1, _mm256_cmp_pd(b1, a1, _CMP_LT_OQ));      // std::min(a1, b1)
        const __m256d a2 = _mm256_add_pd(Lu, cL), b2 = _mm256_add_pd(Ru, cR);
        const __m256d SR = _mm256_blendv_pd(a2, b2, _mm256_cmp_pd(a2, b2, _CMP_LT_OQ));      // std::max(a2, b2)
        __m256d fLr, fLm, fLe, EL, fRr, fRm, fRe, ER;
        vflux(Lr, Lu, Lp, fLr, fLm, fLe, EL);
        vflux(Rr, Ru, Rp, fRr, fRm, fRe, ER);
        const __m256d SLmu = _mm256_sub_pd(SL, Lu), SRmu = _mm256_sub_pd(SR, Ru);
        const __m256d num = _mm256_sub_pd(_mm256_add_pd(_mm256_sub_pd(Rp, Lp), _mm256_mul_pd(_mm256_mul_pd(Lr, Lu), SLmu)),
            _mm256_mul_pd(_mm256_mul_pd(Rr, Ru), SRmu));
        const __m256d den = _mm256_sub_pd(_mm256_mul_pd(Lr, SLmu), _mm256_mul_pd(Rr, SRmu));
        const __m256d Sm = _mm256_div_pd(num, den);
        auto star = [&](__m256d Wr, __m256d Wu, __m256d Wp, __m256d S, __m256d Fr, __m256d Fm, __m256d Fe, __m256d E,
                        __m256d &or_, __m256d &om, __m256d &oe) {
            const __m256d qr = Wr, qm = _mm256_mul_pd(Wr, Wu), qE = E;
            const __m256d Smu = _mm256_sub_pd(S, Wu);
            const __m256d f = _mm256_div_pd(_mm256_mul_pd(Wr, Smu), _mm256_sub_pd(S, Sm));
            const __m256d qsr = f, qsm = _mm256_mul_pd(f, Sm);
            const __m256d inner = _mm256_add_pd(_mm256_div_pd(qE, Wr),
                _mm256_mul_pd(_mm256_sub_pd(Sm, Wu), _mm256_add_pd(Sm, _mm256_div_pd(Wp, _mm256_mul_pd(Wr, Smu)))));
            const __m256d qsE = _mm256_mul_pd(f, inner);
            or_ = _mm256_add_pd(Fr, _mm256_mul_pd(S, _mm256_sub_pd(qsr, qr)));
            om = _mm256_add_pd(Fm, _mm256_mul_pd(S, _mm256_sub_pd(qsm, qm)));
            oe = _mm256_add_pd(Fe, _mm256_mul_pd(S, _mm256_sub_pd(qsE, qE)));
        };
        __m256d sLr, sLm, sLe, sRr, sRm, sRe;
        star(Lr, Lu, Lp, SL, fLr, fLm, fLe, EL, sLr, sLm, sLe);
        star(Rr, Ru, Rp, SR, fRr, fRm, fRe, ER, sRr, sRm, sRe);
        const __m256d mSL = _mm256_cmp_pd(SL, zero, _CMP_GE_OQ), mSR = _mm256_cmp_pd(SR, zero, _CMP_LE_OQ);
        const __m256d mSm = _mm256_cmp_pd(Sm, zero, _CMP_GE_OQ);
        __m256d Fr = _mm256_blendv_pd(sRr, sLr, mSm), Fm = _mm256_blendv_pd(sRm, sLm, mSm), Fe = _mm256_blendv_pd(sRe, sLe, mSm);
        Fr = _mm256_blendv_pd(Fr, fRr, mSR); Fm = _mm256_blendv_pd(Fm, fRm, mSR); Fe = _mm256_blendv_pd(Fe, fRe, mSR);
        Fr = _mm256_blendv_pd(Fr, fLr, mSL); Fm = _mm256_blendv_pd(Fm, fLm, mSL); Fe = _mm256_blendv_pd(Fe, fLe, mSL);
        alignas(32) double tr[4], tm[4], te[4];
        _mm256_store_pd(tr, Fr); _mm256_store_pd(tm, Fm); _mm256_store_pd(te, Fe);
        for (int j = 0; j < 4; ++j) s.F[i + j] = { tr[j], tm[j], te[j] };
    }
    for (; i <= N + 1; ++i) {
        s.F[i] = hllc(Prim{ RR[i], RU[i], RP[i] }, Prim{ LR[i + 1], LU[i + 1], LP[i + 1] }, Cc[i], Cc[i + 1]);
    }
}
bool PipeSolver::s_f32 = PipeSolver::s_simd && !(std::getenv("ESPIPEF32") && std::atoi(std::getenv("ESPIPEF32")) == 0);

// Single-precision version of reconstructAndFluxSimd: the same MUSCL-Hancock reconstruction and
// HLLC fluxes (same operations, same order), 8 faces at a time. The arrays are padded with copies
// of the last cell so the vector loops can run past the end (those lanes are not used). Only the
// fluxes leave in single precision; the update of the (double) state keeps mass and energy exact.
void PipeSolver::reconstructAndFluxF32(Segment &s, double kk) {
    FtzScope ftz;
    const int N = s.N, n = N + 4, cap = n + 24;
    for (std::vector<float> &v : m_f) if ((int)v.size() < cap) v.resize(cap);
    bool fresh = false;
    for (std::vector<float> *v : { &s.fr, &s.fu, &s.fp, &s.fc, &s.fir }) if ((int)v->size() < cap) { v->resize(cap); fresh = true; }
    float *R = s.fr.data(), *U = s.fu.data(), *P = s.fp.data(), *Cc = s.fc.data(), *IRv = s.fir.data();
    float *LR = m_f[5].data(), *LU = m_f[6].data(), *LP = m_f[7].data();
    float *RR = m_f[8].data(), *RU = m_f[9].data(), *RP = m_f[10].data();
    float *FR = m_f[11].data(), *FM = m_f[12].data(), *FE = m_f[13].data();
    // Interior cells come from the mirror written by frictionF32 (or from W); the ghost cells
    // (set by the boundaries in W) and the padding past the end always from W.
    auto pack = [&](int i, int j) {
        const Prim &w = s.W[j];
        R[i] = (float)w.r; U[i] = (float)w.u; P[i] = (float)w.p; Cc[i] = (float)s.C[j];
        IRv[i] = (float)((s.IR[j] > 0) ? s.IR[j] : 1.0 / w.r);
    };
    pack(0, 0); pack(1, 1); pack(N + 2, N + 2); pack(N + 3, N + 3);
    if (!s.fValid) for (int i = 2; i <= N + 1; ++i) pack(i, i);
    // (The padding past the end only feeds lanes that are not used: any valid state will do.)
    if (fresh) for (int i = n; i < cap; ++i) pack(i, n - 1);
    const float g = (float)m_gamma, gm1 = (float)(m_gamma - 1);

    const __m256 sign = _mm256_set1_ps(-0.0f), zero = _mm256_setzero_ps();
    const __m256 two = _mm256_set1_ps(2.0f), half = _mm256_set1_ps(0.5f);
    const __m256 nkk = _mm256_set1_ps((float)-kk), vg = _mm256_set1_ps(g), vgm1 = _mm256_set1_ps(gm1);
    auto vabs = [&](__m256 x) { return _mm256_andnot_ps(sign, x); };
    auto vslope = [&](__m256 a, __m256 b) {
        const __m256 m = _mm256_min_ps(_mm256_min_ps(_mm256_mul_ps(two, vabs(a)), _mm256_mul_ps(two, vabs(b))),
            _mm256_mul_ps(half, vabs(_mm256_add_ps(a, b))));
        const __m256 cs = _mm256_or_ps(_mm256_andnot_ps(sign, m), _mm256_and_ps(sign, a));
        return _mm256_and_ps(_mm256_cmp_ps(_mm256_mul_ps(a, b), zero, _CMP_GT_OQ), cs);
    };

    // Reconstruction, i = 1..N+2 (and past it into the padding).
    for (int i = 1; i <= N + 2; i += 8) {
        const __m256 r = _mm256_loadu_ps(R + i), u = _mm256_loadu_ps(U + i), p = _mm256_loadu_ps(P + i);
        const __m256 dr = vslope(_mm256_sub_ps(r, _mm256_loadu_ps(R + i - 1)), _mm256_sub_ps(_mm256_loadu_ps(R + i + 1), r));
        const __m256 du = vslope(_mm256_sub_ps(u, _mm256_loadu_ps(U + i - 1)), _mm256_sub_ps(_mm256_loadu_ps(U + i + 1), u));
        const __m256 dp = vslope(_mm256_sub_ps(p, _mm256_loadu_ps(P + i - 1)), _mm256_sub_ps(_mm256_loadu_ps(P + i + 1), p));
        const __m256 irw = _mm256_loadu_ps(IRv + i);
        const __m256 evr = _mm256_mul_ps(nkk, _mm256_add_ps(_mm256_mul_ps(u, dr), _mm256_mul_ps(r, du)));
        const __m256 evu = _mm256_mul_ps(nkk, _mm256_add_ps(_mm256_mul_ps(u, du), _mm256_mul_ps(dp, irw)));
        const __m256 evp = _mm256_mul_ps(nkk, _mm256_add_ps(_mm256_mul_ps(_mm256_mul_ps(vg, p), du), _mm256_mul_ps(u, dp)));
        __m256 lr = _mm256_add_ps(_mm256_sub_ps(r, _mm256_mul_ps(half, dr)), evr);
        __m256 lu = _mm256_add_ps(_mm256_sub_ps(u, _mm256_mul_ps(half, du)), evu);
        __m256 lp = _mm256_add_ps(_mm256_sub_ps(p, _mm256_mul_ps(half, dp)), evp);
        __m256 rr = _mm256_add_ps(_mm256_add_ps(r, _mm256_mul_ps(half, dr)), evr);
        __m256 ru = _mm256_add_ps(_mm256_add_ps(u, _mm256_mul_ps(half, du)), evu);
        __m256 rp = _mm256_add_ps(_mm256_add_ps(p, _mm256_mul_ps(half, dp)), evp);
        const __m256 bad = _mm256_or_ps(_mm256_or_ps(_mm256_cmp_ps(lr, zero, _CMP_LE_OQ), _mm256_cmp_ps(lp, zero, _CMP_LE_OQ)),
            _mm256_or_ps(_mm256_cmp_ps(rr, zero, _CMP_LE_OQ), _mm256_cmp_ps(rp, zero, _CMP_LE_OQ)));
        lr = _mm256_blendv_ps(lr, r, bad); lu = _mm256_blendv_ps(lu, u, bad); lp = _mm256_blendv_ps(lp, p, bad);
        rr = _mm256_blendv_ps(rr, r, bad); ru = _mm256_blendv_ps(ru, u, bad); rp = _mm256_blendv_ps(rp, p, bad);
        _mm256_storeu_ps(LR + i, lr); _mm256_storeu_ps(LU + i, lu); _mm256_storeu_ps(LP + i, lp);
        _mm256_storeu_ps(RR + i, rr); _mm256_storeu_ps(RU + i, ru); _mm256_storeu_ps(RP + i, rp);
    }

    // HLLC fluxes, face i between the right state of cell i and the left state of cell i+1.
    auto vflux = [&](__m256 r, __m256 u, __m256 p, __m256 &fr, __m256 &fm, __m256 &fe, __m256 &E) {
        E = _mm256_add_ps(_mm256_div_ps(p, vgm1), _mm256_mul_ps(_mm256_mul_ps(_mm256_mul_ps(half, r), u), u));
        const __m256 ru = _mm256_mul_ps(r, u);
        fr = ru;
        fm = _mm256_add_ps(_mm256_mul_ps(ru, u), p);
        fe = _mm256_mul_ps(u, _mm256_add_ps(E, p));
    };
    for (int i = 1; i <= N + 1; i += 8) {
        const __m256 Lr = _mm256_loadu_ps(RR + i), Lu = _mm256_loadu_ps(RU + i), Lp = _mm256_loadu_ps(RP + i);
        const __m256 Rr = _mm256_loadu_ps(LR + i + 1), Ru = _mm256_loadu_ps(LU + i + 1), Rp = _mm256_loadu_ps(LP + i + 1);
        const __m256 cL = _mm256_loadu_ps(Cc + i), cR = _mm256_loadu_ps(Cc + i + 1);
        const __m256 a1 = _mm256_sub_ps(Lu, cL), b1 = _mm256_sub_ps(Ru, cR);
        const __m256 SL = _mm256_blendv_ps(a1, b1, _mm256_cmp_ps(b1, a1, _CMP_LT_OQ));
        const __m256 a2 = _mm256_add_ps(Lu, cL), b2 = _mm256_add_ps(Ru, cR);
        const __m256 SR = _mm256_blendv_ps(a2, b2, _mm256_cmp_ps(a2, b2, _CMP_LT_OQ));
        __m256 fLr, fLm, fLe, EL, fRr, fRm, fRe, ER;
        vflux(Lr, Lu, Lp, fLr, fLm, fLe, EL);
        vflux(Rr, Ru, Rp, fRr, fRm, fRe, ER);
        const __m256 SLmu = _mm256_sub_ps(SL, Lu), SRmu = _mm256_sub_ps(SR, Ru);
        const __m256 num = _mm256_sub_ps(_mm256_add_ps(_mm256_sub_ps(Rp, Lp), _mm256_mul_ps(_mm256_mul_ps(Lr, Lu), SLmu)),
            _mm256_mul_ps(_mm256_mul_ps(Rr, Ru), SRmu));
        const __m256 den = _mm256_sub_ps(_mm256_mul_ps(Lr, SLmu), _mm256_mul_ps(Rr, SRmu));
        const __m256 Sm = _mm256_div_ps(num, den);
        auto star = [&](__m256 Wr, __m256 Wu, __m256 Wp, __m256 S, __m256 Fr, __m256 Fm, __m256 Fe, __m256 E,
                        __m256 &or_, __m256 &om, __m256 &oe) {
            const __m256 qr = Wr, qm = _mm256_mul_ps(Wr, Wu), qE = E;
            const __m256 Smu = _mm256_sub_ps(S, Wu);
            const __m256 f = _mm256_div_ps(_mm256_mul_ps(Wr, Smu), _mm256_sub_ps(S, Sm));
            const __m256 qsr = f, qsm = _mm256_mul_ps(f, Sm);
            // (qsE - qE written as one expression would lose the small difference of two large
            // energies; with f = qr + (f - qr) it is f * inner - qE = (f - qr) inner + qr (inner - qE/qr)
            // and inner - qE/qr = (Sm - Wu)(Sm + Wp/(Wr Smu)).)
            const __m256 dI = _mm256_mul_ps(_mm256_sub_ps(Sm, Wu), _mm256_add_ps(Sm, _mm256_div_ps(Wp, _mm256_mul_ps(Wr, Smu))));
            const __m256 inner = _mm256_add_ps(_mm256_div_ps(qE, Wr), dI);
            const __m256 dQE = _mm256_add_ps(_mm256_mul_ps(_mm256_sub_ps(f, qr), inner), _mm256_mul_ps(qr, dI));
            or_ = _mm256_add_ps(Fr, _mm256_mul_ps(S, _mm256_sub_ps(qsr, qr)));
            om = _mm256_add_ps(Fm, _mm256_mul_ps(S, _mm256_sub_ps(qsm, qm)));
            oe = _mm256_add_ps(Fe, _mm256_mul_ps(S, dQE));
        };
        __m256 sLr, sLm, sLe, sRr, sRm, sRe;
        star(Lr, Lu, Lp, SL, fLr, fLm, fLe, EL, sLr, sLm, sLe);
        star(Rr, Ru, Rp, SR, fRr, fRm, fRe, ER, sRr, sRm, sRe);
        const __m256 mSL = _mm256_cmp_ps(SL, zero, _CMP_GE_OQ), mSR = _mm256_cmp_ps(SR, zero, _CMP_LE_OQ);
        const __m256 mSm = _mm256_cmp_ps(Sm, zero, _CMP_GE_OQ);
        __m256 Fr = _mm256_blendv_ps(sRr, sLr, mSm), Fm = _mm256_blendv_ps(sRm, sLm, mSm), Fe = _mm256_blendv_ps(sRe, sLe, mSm);
        Fr = _mm256_blendv_ps(Fr, fRr, mSR); Fm = _mm256_blendv_ps(Fm, fRm, mSR); Fe = _mm256_blendv_ps(Fe, fRe, mSR);
        Fr = _mm256_blendv_ps(Fr, fLr, mSL); Fm = _mm256_blendv_ps(Fm, fLm, mSL); Fe = _mm256_blendv_ps(Fe, fLe, mSL);
        _mm256_storeu_ps(FR + i, Fr); _mm256_storeu_ps(FM + i, Fm); _mm256_storeu_ps(FE + i, Fe);
    }
    // (Only the end faces go to F, where the boundaries may replace them; finishStep takes the
    // interior faces from FR/FM/FE.)
    s.F[1] = { FR[1], FM[1], FE[1] };
    s.F[N + 1] = { FR[N + 1], FM[N + 1], FE[N + 1] };
}

// Friction, heat, primitives and sound speed in single precision, 8 cells at a time (f32 path).
// The state update itself (momentum and energy) is done in double; the primitives go to the
// segment's single-precision mirror only. Stops at the end or at a block with a floored pressure
// (the scalar loop does those). Returns the first cell not done.
int PipeSolver::frictionF32(Segment &s, double dt, int i0, double &smax) {
    FtzScope ftz;
    const int last = s.N + 1;
    const double d = s.diameter;
    const __m256 vgm1 = _mm256_set1_ps((float)(m_gamma - 1)), vinvR = _mm256_set1_ps((float)(1.0 / m_R));
    const __m256 half = _mm256_set1_ps(0.5f), one = _mm256_set1_ps(1.0f), vd = _mm256_set1_ps((float)d);
    const __m256 vkf = _mm256_set1_ps((float)(dt / (2 * d))), vkh = _mm256_set1_ps((float)(dt * 4 / d));
    const __m256 c0125 = _mm256_set1_ps(0.125f), vcp = _mm256_set1_ps((float)cp()), vhf = _mm256_set1_ps((float)m_params.heatFloor);
    const __m256 vTw = _mm256_set1_ps((float)m_params.wallTemperature), vg = _mm256_set1_ps((float)m_gamma);
    const __m256 vfloor = _mm256_set1_ps((float)m_pFloor), sign = _mm256_set1_ps(-0.0f);
    const float *tab = m_fTableF.data();
    const __m256 tab0 = _mm256_set1_ps(m_fTableF.front()), tabBack = _mm256_set1_ps(m_fTableF.back());
    const __m256i mask8 = _mm256_set1_epi32(0xFF), bias = _mm256_set1_epi32(127);
    const __m256i mant = _mm256_set1_epi32((1 << 23) - 1), low18 = _mm256_set1_epi32((1 << 18) - 1);
    const __m256i octs = _mm256_set1_epi32(FrictionOctaves - 1), zeroI = _mm256_setzero_si256();
    const __m256i lastI = _mm256_set1_epi32((int)m_fTableF.size() - 2);
    const __m256 inv18 = _mm256_set1_ps(1.0f / (float)(1 << 18));
    float *Fr = s.fr.data(), *Fu = s.fu.data(), *Fp = s.fp.data(), *Fc = s.fc.data(), *Fir = s.fir.data();
    __m256 vmax = _mm256_set1_ps((float)smax);
    int i = i0;
    for (; i + 7 <= last; i += 8) {
        Cons *q = &s.Q[i];
        alignas(32) double rd[8], md[8], Ed[8];
        // (Straight into registers: scalar stores read back as a vector stall the store forwarding.)
        const __m256d rmin = _mm256_set1_pd(1e-6);
        const __m256d rd0 = _mm256_max_pd(_mm256_set_pd(q[3].r, q[2].r, q[1].r, q[0].r), rmin);
        const __m256d rd1 = _mm256_max_pd(_mm256_set_pd(q[7].r, q[6].r, q[5].r, q[4].r), rmin);
        const __m256d md0 = _mm256_set_pd(q[3].m, q[2].m, q[1].m, q[0].m), md1 = _mm256_set_pd(q[7].m, q[6].m, q[5].m, q[4].m);
        const __m256d Ed0 = _mm256_set_pd(q[3].E, q[2].E, q[1].E, q[0].E), Ed1 = _mm256_set_pd(q[7].E, q[6].E, q[5].E, q[4].E);
        const __m256 r = _mm256_set_m128(_mm256_cvtpd_ps(rd1), _mm256_cvtpd_ps(rd0));
        const __m256 m = _mm256_set_m128(_mm256_cvtpd_ps(md1), _mm256_cvtpd_ps(md0));
        const __m256 E = _mm256_set_m128(_mm256_cvtpd_ps(Ed1), _mm256_cvtpd_ps(Ed0));
        const __m256 ir = _mm256_div_ps(one, r);
        const __m256 u0 = _mm256_mul_ps(m, ir);
        const __m256 T = _mm256_mul_ps(_mm256_mul_ps(_mm256_mul_ps(vgm1, _mm256_sub_ps(E, _mm256_mul_ps(_mm256_mul_ps(half, m), u0))), ir), vinvR);
        const __m256 au = _mm256_andnot_ps(sign, u0);
        const __m256 mu = _mm256_set_m128(_mm256_cvtpd_ps(_mm256_loadu_pd(&s.mu[i + 4])), _mm256_cvtpd_ps(_mm256_loadu_pd(&s.mu[i])));
        const __m256 Re = _mm256_mul_ps(_mm256_mul_ps(_mm256_mul_ps(r, au), vd), mu);
        // Darcy factor from the table (frictionFactor on the float bits: exponent, top 5 mantissa bits).
        const __m256 low = _mm256_cmp_ps(Re, one, _CMP_NGT_UQ);
        const __m256i bits = _mm256_castps_si256(Re);
        const __m256i e = _mm256_sub_epi32(_mm256_and_si256(_mm256_srli_epi32(bits, 23), mask8), bias);
        const __m256 high = _mm256_castsi256_ps(_mm256_cmpgt_epi32(e, octs));
        const __m256i mb = _mm256_and_si256(bits, mant);
        __m256i idx = _mm256_add_epi32(_mm256_slli_epi32(e, 5), _mm256_srli_epi32(mb, 18));
        idx = _mm256_min_epi32(_mm256_max_epi32(idx, zeroI), lastI);
        const __m256 t = _mm256_mul_ps(_mm256_cvtepi32_ps(_mm256_and_si256(mb, low18)), inv18);
        const __m256 f0 = _mm256_i32gather_ps(tab, idx, 4), f1 = _mm256_i32gather_ps(tab + 1, idx, 4);
        __m256 fD = _mm256_add_ps(_mm256_mul_ps(f0, _mm256_sub_ps(one, t)), _mm256_mul_ps(f1, t));
        fD = _mm256_blendv_ps(fD, tabBack, high);
        fD = _mm256_blendv_ps(fD, tab0, low);
        // m / (1 + x) = m - m x / (1 + x); energy gains the wall heat.
        const __m256 x = _mm256_mul_ps(_mm256_mul_ps(vkf, fD), au);
        const __m256 corr = _mm256_div_ps(x, _mm256_add_ps(one, x));
        const __m256 heat = _mm256_mul_ps(_mm256_mul_ps(vkh, _mm256_add_ps(_mm256_mul_ps(_mm256_mul_ps(_mm256_mul_ps(_mm256_mul_ps(fD, c0125), r), vcp), au), vhf)),
            _mm256_sub_ps(vTw, T));
        const __m256d mN0 = _mm256_sub_pd(md0, _mm256_mul_pd(md0, _mm256_cvtps_pd(_mm256_castps256_ps128(corr))));
        const __m256d mN1 = _mm256_sub_pd(md1, _mm256_mul_pd(md1, _mm256_cvtps_pd(_mm256_extractf128_ps(corr, 1))));
        const __m256d EN0 = _mm256_add_pd(Ed0, _mm256_cvtps_pd(_mm256_castps256_ps128(heat)));
        const __m256d EN1 = _mm256_add_pd(Ed1, _mm256_cvtps_pd(_mm256_extractf128_ps(heat, 1)));
        const __m256 mf = _mm256_set_m128(_mm256_cvtpd_ps(mN1), _mm256_cvtpd_ps(mN0));
        const __m256 Ef = _mm256_set_m128(_mm256_cvtpd_ps(EN1), _mm256_cvtpd_ps(EN0));
        const __m256 u = _mm256_mul_ps(mf, ir);
        const __m256 p = _mm256_mul_ps(vgm1, _mm256_sub_ps(Ef, _mm256_mul_ps(_mm256_mul_ps(half, mf), u)));
        if (_mm256_movemask_ps(_mm256_cmp_ps(p, vfloor, _CMP_LT_OQ)) != 0) break;
        const __m256 c = _mm256_sqrt_ps(_mm256_mul_ps(_mm256_mul_ps(vg, p), ir));
        vmax = _mm256_max_ps(vmax, _mm256_add_ps(_mm256_andnot_ps(sign, u), c));
        _mm256_store_pd(rd, rd0); _mm256_store_pd(rd + 4, rd1);
        _mm256_store_pd(md, mN0); _mm256_store_pd(md + 4, mN1);
        _mm256_store_pd(Ed, EN0); _mm256_store_pd(Ed + 4, EN1);
        for (int j = 0; j < 8; ++j) { q[j].r = rd[j]; q[j].m = md[j]; q[j].E = Ed[j]; }
        _mm256_storeu_ps(Fr + i, r); _mm256_storeu_ps(Fu + i, u); _mm256_storeu_ps(Fp + i, p);
        _mm256_storeu_ps(Fc + i, c); _mm256_storeu_ps(Fir + i, ir);
    }
    alignas(32) float mx[8];
    _mm256_store_ps(mx, vmax);
    for (int j = 0; j < 8; ++j) smax = std::max(smax, (double)mx[j]);
    return i;
}

double PipeSolver::s_stageTime[6] = { 0 };

namespace {
    using StageClock = std::chrono::steady_clock;
    inline StageClock::time_point stageNow() { return PipeSolver::s_stageProf ? StageClock::now() : StageClock::time_point(); }
    inline void stageAdd(int i, StageClock::time_point &t0) {
        if (!PipeSolver::s_stageProf) return;
        const StageClock::time_point t1 = StageClock::now();
        PipeSolver::s_stageTime[i] += std::chrono::duration<double>(t1 - t0).count();
        t0 = t1;
    }
}

void PipeSolver::prepareAdvance() {
    StageClock::time_point st = stageNow();
    // (Viscosity follows the temperature, which changes slowly; refreshed every 8th advance.)
    if (++m_sinceViscosity >= 8) { updateViscosity(); m_sinceViscosity = 0; }
    stageAdd(5, st);
    if (m_lastMaxSpeed <= 0) m_lastMaxSpeed = maxSignalSpeed();
}

double PipeSolver::maxStableDt() const {
    double minDx = m_seg.front().dx;
    for (const Segment &s : m_seg) minDx = std::min(minDx, s.dx);
    return m_params.cfl * minDx / std::max(1.0, m_lastMaxSpeed);
}

void PipeSolver::beginStep(double dt) {
    StageClock::time_point st = stageNow();
    const size_t S = m_seg.size();
    for (Segment &s : m_seg) refreshPrimitives(s);
    if (m_params.head != End::External) closedEnd(m_seg.front(), true);   // inlet and dead end: wall
    for (size_t k = 0; k + 1 < S; ++k) junction(m_seg[k], m_seg[k + 1]);
    if (m_params.tail == End::Outlet) outletBoundary(m_seg.back(), dt);
    else if (m_params.tail == End::Closed) closedEnd(m_seg.back(), false);
    stageAdd(0, st);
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
    StageClock::time_point st = stageNow();
    for (size_t k = 0; k < S; ++k) {
        Segment &s = m_seg[k];
        const int N = s.N;
        const double kk = dt / (2 * s.dx);
        if (s_f32 && m_params.mcLimiter) {
            reconstructAndFluxF32(s, kk);
            stageAdd(2, st);
        }
        else if (s_simd && m_params.mcLimiter) {
            reconstructAndFluxSimd(s, kk);
            stageAdd(2, st);
        }
        else {
        // MUSCL-Hancock: limited slopes, half-step evolution of the face values.
        for (int i = 1; i <= N + 2; ++i) {
            const Prim &w = s.W[i];
            const Prim d = {
                slope(w.r - s.W[i - 1].r, s.W[i + 1].r - w.r),
                slope(w.u - s.W[i - 1].u, s.W[i + 1].u - w.u),
                slope(w.p - s.W[i - 1].p, s.W[i + 1].p - w.p) };
            const double irw = (s.IR[i] > 0) ? s.IR[i] : 1.0 / w.r;
            const Prim ev = {
                -kk * (w.u * d.r + w.r * d.u),
                -kk * (w.u * d.u + d.p * irw),
                -kk * (g * w.p * d.u + w.u * d.p) };
            s.WL[i] = { w.r - 0.5 * d.r + ev.r, w.u - 0.5 * d.u + ev.u, w.p - 0.5 * d.p + ev.p };
            s.WR[i] = { w.r + 0.5 * d.r + ev.r, w.u + 0.5 * d.u + ev.u, w.p + 0.5 * d.p + ev.p };
            if (s.WL[i].r <= 0 || s.WL[i].p <= 0 || s.WR[i].r <= 0 || s.WR[i].p <= 0) { s.WL[i] = w; s.WR[i] = w; }
        }
        stageAdd(1, st);
        for (int i = 1; i <= N + 1; ++i) s.F[i] = hllc(s.WR[i], s.WL[i + 1], s.C[i], s.C[i + 1]);
        stageAdd(2, st);
        }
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
        if (s_f32 && m_params.mcLimiter) {
            // Interior faces in single precision (each face value is used by both of its cells, so
            // mass and energy stay exact); the end faces (boundaries, junctions) in double.
            const float *FR = m_f[11].data(), *FM = m_f[12].data(), *FE = m_f[13].data();
            for (int i = 2; i <= N + 1; ++i) {
                const bool a = (i == 2), b = (i == N + 1);
                const double lr = a ? s.F[1].r : (double)FR[i - 1], lm = a ? s.F[1].m : (double)FM[i - 1], le = a ? s.F[1].E : (double)FE[i - 1];
                const double rr = b ? s.F[N + 1].r : (double)FR[i], rm = b ? s.F[N + 1].m : (double)FM[i], re = b ? s.F[N + 1].E : (double)FE[i];
                s.Q[i].r -= c * (rr - lr);
                s.Q[i].m -= c * (rm - lm);
                s.Q[i].E -= c * (re - le);
            }
        }
        else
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

    stageAdd(3, st);
    // Wall friction (semi-implicit) and heat, section losses, positivity, signal speed.
    const bool perCell = m_params.roughness >= 0;
    const double cpv = cp();
    double smax = 0;
    for (Segment &s : m_seg) {
        const double d = s.diameter, kf = dt / (2 * d), kh = dt * 4 / d;
        const bool extra = s.sigA > 0 || s.sigL > 0 || s.zetaPerLength > 0;
        const double gm1 = m_gamma - 1, invRgas = 1.0 / m_R;
        const double Tw = m_params.wallTemperature, hf = m_params.heatFloor;
        const bool f32seg = s_f32 && m_params.mcLimiter;
        const bool vec = perCell && !extra;
        if (f32seg) for (std::vector<float> *v : { &s.fr, &s.fu, &s.fp, &s.fc, &s.fir }) if ((int)v->size() < s.N + 28) v->resize(s.N + 28);
        auto scalarCell = [&](int i) {
                Cons &q = s.Q[i];
                q.r = std::max(q.r, 1e-6);
                const double ir = 1.0 / q.r;                 // one division per cell for the state
                const double u0 = q.m * ir;
                const double T = gm1 * (q.E - 0.5 * q.m * u0) * ir * invRgas;
                const double au = std::abs(u0);
                const double fD = perCell ? frictionFactor(q.r * au * d * s.mu[i]) : m_params.friction;
                if (!extra) {
                    q.m /= 1 + kf * fD * au;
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
                q.E += kh * (fD * 0.125 * q.r * cpv * au + hf) * (Tw - T);
                Prim w = { q.r, q.m * ir, 0.0 };
                w.p = gm1 * (q.E - 0.5 * q.m * w.u);
                if (w.p < m_pFloor) { w.p = m_pFloor; q = toCons(w); }
                s.W[i] = w;
                s.IR[i] = ir;
                s.C[i] = std::sqrt(m_gamma * w.p * ir);
                smax = std::max(smax, std::abs(w.u) + s.C[i]);
            if (f32seg) { s.fr[i] = (float)w.r; s.fu[i] = (float)w.u; s.fp[i] = (float)w.p; s.fc[i] = (float)s.C[i]; s.fir[i] = (float)ir; }
        };
        int i = 2;
        if (!f32seg && s_simd && vec) i = frictionSimd(s, dt, i, smax);
        while (i <= s.N + 1) {
            if (f32seg && vec) i = frictionF32(s, dt, i, smax);
            const int stop = (f32seg && vec) ? std::min(s.N + 1, i + 7) : s.N + 1;
            for (; i <= stop; ++i) scalarCell(i);
        }
        if (f32seg) {
            // Exact doubles for the two cells at each end (boundaries, junctions, couplings read them).
            for (int j : { 2, 3, s.N, s.N + 1 }) {
                if (j < 2 || j > s.N + 1) continue;
                s.W[j] = toPrim(s.Q[j]); s.IR[j] = 1.0 / s.W[j].r; s.C[j] = std::sqrt(m_gamma * s.W[j].p * s.IR[j]);
            }
        }
        s.fValid = f32seg;
        s.wValid = true;
    }
    m_lastMaxSpeed = smax;
    stageAdd(4, st);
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

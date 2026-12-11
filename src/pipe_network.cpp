#include "../include/pipe_network.h"

#include <algorithm>
#include <cmath>

// See pipe_network.h (Xan & Claude).

PipeNetwork::PipeNetwork() { /* void */ }
PipeNetwork::~PipeNetwork() { /* void */ }

int PipeNetwork::addPipe(const PipeSolver::Parameters &params) {
    m_pipes.emplace_back(new PipeSolver);
    m_pipes.back()->initialize(params);
    return (int)m_pipes.size() - 1;
}

int PipeNetwork::addNode() {
    m_nodes.emplace_back();
    return (int)m_nodes.size() - 1;
}

void PipeNetwork::connect(int node, int pipe, bool head) {
    m_nodes[node].branches.push_back({ pipe, head });
}

void PipeNetwork::initialize() {
    m_outletFlux.assign(m_pipes.size(), 0.0);
    m_outletAccum.assign(m_pipes.size(), 0.0);
    m_steps = 0;
}

int PipeNetwork::getCellCount() const {
    int n = 0;
    for (const auto &p : m_pipes) n += p->getCellCount();
    return n;
}

void PipeNetwork::solveNode(const Node &node) {
    const int n = (int)node.branches.size();
    if (n == 0) return;
    struct B { PipeSolver *pipe; bool head; PipeSolver::EndState e; double Z, J, gamma, R, cp; };
    B b[16];
    const int nb = std::min(n, 16);
    for (int i = 0; i < nb; ++i) {
        PipeSolver &p = *m_pipes[node.branches[i].pipe];
        const PipeSolver::EndState e = p.endState(node.branches[i].head);
        const double g = p.getGamma(), R = p.getGasConstant();
        b[i] = { &p, node.branches[i].head, e, e.r * e.c, e.p + e.r * e.c * e.uIn, g, R, g * R / (g - 1) };
    }

    // Velocity into the node of branch i for a node pressure P: inflow (J > P) dumps its dynamic
    // head (p_i = P); outflow accelerates from rest (p_i = P - rho u^2 / 2).
    auto velocity = [&](const B &x, double P) {
        const double d = x.J - P;
        if (d >= 0) return d / x.Z;
        const double rho = x.e.r;
        return (x.Z - std::sqrt(x.Z * x.Z - 2 * rho * d)) / rho;   // negative
    };
    auto massIn = [&](double P) {
        double m = 0;
        for (int i = 0; i < nb; ++i) m += b[i].e.area * b[i].e.r * velocity(b[i], P);
        return m;
    };

    double v[16], pb[16], rho[16], h0[16];
    bool solved = false;

    if (node.collector) {
        // Axial momentum balance. Upstream branches (pipe tails) share the entry pressure Pe,
        // the downstream branch (the head) has its own pressure pd:
        //   mass:     sum A_i rho_i v_i = A_d rho_d w
        //   momentum: Pe A_d + sum rho_i v_i^2 A_i = pd A_d + rho_d w^2 A_d
        // with v_i = (J_i - Pe) / Z_i (into the node), w = (pd - J_d) / Z_d (out of it).
        int down = -1, nDown = 0;
        for (int i = 0; i < nb; ++i) if (b[i].head) { down = i; ++nDown; }
        if (nDown == 1 && nb >= 2) {
            const B &d = b[down];
            const double Ad = d.e.area, rd = d.e.r, Zd = d.Z;
            auto eval = [&](double Pe, double pd, double &F1, double &F2) {
                F1 = 0; F2 = Pe * Ad - pd * Ad;
                for (int i = 0; i < nb; ++i) {
                    if (i == down) continue;
                    const double vi = (b[i].J - Pe) / b[i].Z;
                    F1 += b[i].e.area * b[i].e.r * vi;
                    F2 += b[i].e.r * vi * vi * b[i].e.area;
                }
                const double w = (pd - d.J) / Zd;
                F1 -= Ad * rd * w;
                F2 -= rd * w * w * Ad;
            };
            // Start: common pressure from the mass balance (acoustic, no momentum terms).
            double sa = Ad * rd / Zd, sj = Ad * rd * d.J / Zd;
            for (int i = 0; i < nb; ++i) if (i != down) { sa += b[i].e.area * b[i].e.r / b[i].Z; sj += b[i].e.area * b[i].e.r * b[i].J / b[i].Z; }
            double Pe = sj / sa, pd = Pe;
            bool ok = true;
            for (int it = 0; it < 12; ++it) {
                double F1, F2;
                eval(Pe, pd, F1, F2);
                if (std::abs(F1) < 1e-10 && std::abs(F2) < 1e-6 * Ad * std::max(1.0, std::abs(Pe))) break;
                // Analytic Jacobian.
                double a11 = 0, a21 = Ad;
                for (int i = 0; i < nb; ++i) {
                    if (i == down) continue;
                    const double vi = (b[i].J - Pe) / b[i].Z;
                    a11 -= b[i].e.area * b[i].e.r / b[i].Z;
                    a21 -= 2 * b[i].e.r * vi * b[i].e.area / b[i].Z;
                }
                const double w = (pd - d.J) / Zd;
                const double a12 = -Ad * rd / Zd;
                const double a22 = -Ad - 2 * rd * w * Ad / Zd;
                const double det = a11 * a22 - a12 * a21;
                if (!(std::abs(det) > 1e-30)) { ok = false; break; }
                double dPe = (-F1 * a22 + F2 * a12) / det;
                double dpd = (-a11 * F2 + a21 * F1) / det;
                const double lim = 0.5 * std::max(Pe, pd);
                dPe = std::max(-lim, std::min(lim, dPe));
                dpd = std::max(-lim, std::min(lim, dpd));
                Pe += dPe; pd += dpd;
                if (!(Pe > 1000 && pd > 1000)) { ok = false; break; }
            }
            if (ok) {
                for (int i = 0; i < nb; ++i) {
                    if (i == down) { v[i] = -(pd - d.J) / Zd; pb[i] = pd; }      // v: into the node
                    else { v[i] = (b[i].J - Pe) / b[i].Z; pb[i] = Pe; }
                }
                solved = true;
            }
        }
    }

    // Bracket: at P = min J every branch flows in (m >= 0), at P = max J every branch flows out.
    double lo = b[0].J, hi = b[0].J;
    for (int i = 1; i < nb; ++i) { lo = std::min(lo, b[i].J); hi = std::max(hi, b[i].J); }
    double P = 0.5 * (lo + hi);
    if (!solved && hi - lo > 1e-9) {
        double a = lo, fa = massIn(lo), c = hi, fc = massIn(hi);
        int side = 0;
        for (int it = 0; it < 40; ++it) {
            P = (fc * a - fa * c) / (fc - fa);
            if (!(P > a && P < c)) P = 0.5 * (a + c);
            const double f = massIn(P);
            if (std::abs(f) < 1e-12 + 1e-9 * (std::abs(fa) + std::abs(fc))) break;
            if ((f > 0) == (fa > 0)) { a = P; fa = f; if (side == -1) fc *= 0.5; side = -1; }
            else { c = P; fc = f; if (side == 1) fa *= 0.5; side = 1; }
        }
    }
    P = std::max(P, 100.0);

    // Branch states; inflowing branches set the mixed stagnation enthalpy.
    double mIn = 0, hIn = 0, mOutRaw = 0;
    for (int i = 0; i < nb; ++i) {
        const B &x = b[i];
        if (!solved) {
            v[i] = velocity(x, P);
            pb[i] = (v[i] >= 0) ? P : std::max(100.0, P - 0.5 * x.e.r * v[i] * v[i]);
        }
        if (v[i] >= 0) {
            rho[i] = x.e.r * std::pow(std::max(pb[i], 100.0) / x.e.p, 1 / x.gamma);
            h0[i] = x.cp * (x.e.p / (x.e.r * x.R)) + 0.5 * x.e.uIn * x.e.uIn;   // stagnation, from the cell
            const double m = x.e.area * rho[i] * v[i];
            mIn += m; hIn += m * h0[i];
        }
    }
    const double h0Mix = (mIn > 1e-12) ? hIn / mIn : 0.0;
    for (int i = 0; i < nb; ++i) {
        if (v[i] >= 0) continue;
        const B &x = b[i];
        const double hStatic = std::max(1000.0, h0Mix - 0.5 * v[i] * v[i]);
        const double T = (mIn > 1e-12) ? hStatic / x.cp : x.e.p / (x.e.r * x.R);
        rho[i] = pb[i] / (x.R * T);
        h0[i] = (mIn > 1e-12) ? h0Mix : x.cp * T + 0.5 * v[i] * v[i];
        mOutRaw += x.e.area * rho[i] * (-v[i]);
    }
    // Mass goes through exactly: scale the outflowing branches.
    const double scale = (mOutRaw > 1e-12) ? mIn / mOutRaw : 0.0;

    for (int i = 0; i < nb; ++i) {
        const B &x = b[i];
        double vi = v[i];
        if (vi < 0) vi *= (mIn > 1e-12) ? scale : 0.0;
        const double uAxis = x.head ? -vi : vi;          // along the pipe, + toward its tail
        const double r = rho[i];
        const PipeSolver::Prim ghost{ r, uAxis, pb[i] };
        const PipeSolver::Cons flux{ r * uAxis, r * uAxis * uAxis + pb[i], r * uAxis * h0[i] };
        x.pipe->setEnd(x.head, ghost, flux);
    }
}

double PipeNetwork::advance(double dt, const double *mdotIn, const double *hIn) {
    const int np = (int)m_pipes.size();
    double dtMax = 1e9;
    for (auto &p : m_pipes) { p->prepareAdvance(); dtMax = std::min(dtMax, p->maxStableDt()); }
    const int n = std::max(1, (int)std::ceil(dt / dtMax));
    const double h = dt / n;
    std::fill(m_outletAccum.begin(), m_outletAccum.end(), 0.0);
    for (int s = 0; s < n; ++s) {
        for (auto &p : m_pipes) p->beginStep(h);
        for (const Node &node : m_nodes) solveNode(node);
        for (int i = 0; i < np; ++i) {
            m_outletAccum[i] += m_pipes[i]->finishStep(h, mdotIn ? mdotIn[i] : 0.0, hIn ? hIn[i] : 0.0) * h;
        }
    }
    m_steps += n;
    double total = 0;
    for (int i = 0; i < np; ++i) { m_outletFlux[i] = m_outletAccum[i] / dt; total += m_outletFlux[i]; }
    return total;
}

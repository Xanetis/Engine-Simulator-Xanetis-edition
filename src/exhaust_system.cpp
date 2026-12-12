#include "../include/exhaust_system.h"

#include "../include/units.h"
#include <cstdlib>
#include "../include/pipe_solver.h"
#include "../include/pipe_network.h"
#include "../include/forced_induction.h"

#include <algorithm>
#include <cmath>

ExhaustSystem::ExhaustSystem() {
    m_primaryFlowRate = 0;
    m_outletFlowRate = 0;
    m_collectorCrossSectionArea = 0;
    m_length = 0;
    m_primaryTubeLength = 0;
    m_audioVolume = 0;
    m_velocityDecay = 0;
    m_flow = 0;
    m_index = -1;
    m_impulseResponse = nullptr;
}

ExhaustSystem::~ExhaustSystem() {
    delete m_pipe;
    delete m_net;
}

void ExhaustSystem::initialize(const Parameters &params) {
    const double systemWidth = std::sqrt(params.collectorCrossSectionArea);
    const double volume = params.collectorCrossSectionArea * params.length;
    const double systemLength = params.length;
    m_system.initialize(
            units::pressure(1.0, units::atm),
            volume,
            units::celcius(25.0));
    m_system.setGeometry(
        systemLength,
        systemWidth,
        1.0,
        0.0);

    m_atmosphere.initialize(
        units::pressure(1.0, units::atm),
        units::volume(1000.0, units::m3),
        units::celcius(25.0));
    m_atmosphere.setGeometry(
        units::distance(10.0, units::m),
        units::distance(10.0, units::m),
        1.0,
        0.0);

    m_primaryFlowRate = params.primaryFlowRate;
    m_audioVolume = params.audioVolume;
    m_outletFlowRate = params.outletFlowRate;
    m_collectorCrossSectionArea = params.collectorCrossSectionArea;
    m_velocityDecay = params.velocityDecay;
    m_impulseResponse = params.impulseResponse;
    m_length = params.length;
    m_primaryTubeLength = params.primaryTubeLength;
    m_rasp = params.rasp;
    m_afterfire = params.afterfire;
    m_dryMix = params.dryMix;

    delete m_pipe;
    m_pipe = nullptr;
    if (params.pipePhysics > 0) {
        PipeSolver::Parameters pp;
        pp.length = params.length;
        pp.diameter = std::sqrt(4 * params.collectorCrossSectionArea / constants::pi);
        pp.dx = params.pipeDx;
        pp.roughness = params.pipeRoughness;
        pp.wallTemperature = params.pipeWallTemperature;
        // Muffler, cat and resonator as pipe sections (uniform segments joined by junctions;
        // validated: expansion chamber transmission loss within 0.3 dB of theory to ~1 kHz at
        // 1.5 cm cells). Geometry from the 0..1 amounts, typical of road cars.
        const double L = params.length;
        if (params.pipeCat > 0) {
            PipeSolver::Section s;
            s.x0 = 0.25 * L; s.x1 = s.x0 + std::min(0.25, 0.15 * L);
            s.areaRatio = 2.0;
            s.linearResistance = 600.0 * params.pipeCat;
            s.acousticDamping = 300.0 * params.pipeCat;
            pp.sections.push_back(s);
        }
        if (params.pipeResonator > 0) {
            PipeSolver::Section s;
            const double len = std::min(0.3, 0.12 * L);
            s.x0 = 0.55 * L - 0.5 * len; s.x1 = s.x0 + len;
            s.areaRatio = 1.0 + 3.0 * params.pipeResonator;
            s.acousticDamping = 500.0 * params.pipeResonator;
            pp.sections.push_back(s);
        }
        if (params.pipeMuffler > 0) {
            PipeSolver::Section s;
            const double tail = std::min(0.3, 0.15 * L);
            const double len = std::min(0.3 + 0.25 * params.pipeMuffler, 0.35 * L);
            s.x1 = L - tail; s.x0 = s.x1 - len;
            s.areaRatio = 1.0 + 8.0 * params.pipeMuffler;
            s.acousticDamping = 1500.0 * params.pipeMuffler;
            s.lossCoefficient = 1.0 * params.pipeMuffler;
            pp.sections.push_back(s);
        }
        m_pipe = new PipeSolver;
        m_pipe->initialize(pp);
        m_pipeLayout = (int)std::lround(params.pipeLayout);
        m_balanceAt = params.pipeBalanceAt;
        m_balanceDiameter = (params.pipeBalanceDiameter > 0) ? params.pipeBalanceDiameter : 0.6 * pp.diameter;
        m_balanceLength = params.pipeBalanceLength;
        m_pipeCoolKnee = params.pipeCoolKnee;
        m_pipeCoolEta = params.pipeCoolEta;
        m_pipeSourceLowpass = params.pipeSourceLowpass;
        m_pipeFeedback = params.pipePhysics >= 2;
        m_pipeTurbulence = params.pipeTurbulence;
        m_turbRng = 0x9E3779B97F4A7C15ull ^ (uint64_t)(params.length * 1e6);
        m_pipeTurbineVolume = params.pipeTurbineVolume;
        m_pipeCollectorVolume = params.pipeCollectorVolume;
        m_housingReady = false;
    }
}

void ExhaustSystem::destroy() {
    delete m_pipe;
    m_pipe = nullptr;
    delete m_net;
    m_net = nullptr;
}

void ExhaustSystem::pipeInject(double dm, double temperature) {
    double T = temperature;
    // (Port heat-loss stand-in for the ATG cylinder; the realistic model has real port losses.)
    if (!GasSystem::realThermo() && T > m_pipeCoolKnee) T = m_pipeCoolKnee + (T - m_pipeCoolKnee) * m_pipeCoolEta;
    m_pipeDm += dm;
    if (dm > 0) { m_pipeDmT += dm * T; m_pipeDmPos += dm; }
}

void ExhaustSystem::buildPipeNetwork(const std::vector<CylinderLink> &cylinders) {
    if (m_pipe == nullptr || m_pipeLayout <= 0 || cylinders.empty()) return;
    // The main pipe's parameters (diameter, sections, cell size, ...) from the single pipe.
    PipeSolver::Parameters base = m_pipe->getParameters();
    // Main pipes (after the collector / per cylinder) use 3 cm cells, the primaries keep the finer
    // ones (real-time study R3, 2026-12-12: ~15% less CPU for a V8; the pipe sound loses some
    // energy above ~2 kHz in the measurement, not heard in the A/B). ESPIPEDXMAIN=<m> overrides.
    PipeSolver::Parameters mainBase = base;
    mainBase.dx = std::max(base.dx, 0.03);
    if (const char *dxm = std::getenv("ESPIPEDXMAIN")) mainBase.dx = std::max(0.005, std::atof(dxm));
    PipeNetwork *net = new PipeNetwork;
    int maxChamber = 0;
    for (const CylinderLink &c : cylinders) maxChamber = std::max(maxChamber, c.chamber);
    m_netInletOfChamber.assign(maxChamber + 1, -1);

    auto primary = [&](const CylinderLink &c) {
        PipeSolver::Parameters p = base;
        p.sections.clear();
        p.length = std::max(0.1, c.primaryLength);
        p.diameter = std::sqrt(4 * c.primaryArea / constants::pi);
        p.head = PipeSolver::End::Inlet;
        p.tail = PipeSolver::End::External;
        return p;
    };
    auto shifted = [&](PipeSolver::Parameters p, double x0, double x1) {
        // The part [x0, x1] of the main pipe, sections moved accordingly.
        std::vector<PipeSolver::Section> secs;
        for (PipeSolver::Section s : p.sections) {
            if (s.x1 <= x0 || s.x0 >= x1) continue;
            s.x0 = std::max(s.x0, x0) - x0; s.x1 = std::min(s.x1, x1) - x0;
            secs.push_back(s);
        }
        p.sections = secs;
        p.length = x1 - x0;
        return p;
    };

    if (m_pipeLayout == 1) {
        // N-1: primaries join the main pipe at one collector node.
        const int node = net->addNode();
        net->setCollector(node, true);
        for (const CylinderLink &c : cylinders) {
            const int i = net->addPipe(primary(c));
            net->connect(node, i, false);
            m_netInletOfChamber[c.chamber] = i;
        }
        PipeSolver::Parameters main = mainBase;
        main.head = PipeSolver::End::External; main.tail = PipeSolver::End::Outlet;
        net->connect(node, net->addPipe(main), true);
    }
    else {
        // N-N: per cylinder a primary and a main pipe with its own muffler and outlet; optional
        // balance pipes between neighbouring main pipes at m_balanceAt.
        const bool balance = m_balanceAt > 0.05 && m_balanceAt < base.length - 0.1 && cylinders.size() > 1;
        std::vector<int> balanceNodes;
        for (const CylinderLink &c : cylinders) {
            const int head = net->addNode();
            net->setCollector(head, true);                   // primary -> main pipe
            const int ip = net->addPipe(primary(c));
            net->connect(head, ip, false);
            m_netInletOfChamber[c.chamber] = ip;
            if (balance) {
                PipeSolver::Parameters a = shifted(mainBase, 0, m_balanceAt), b = shifted(mainBase, m_balanceAt, base.length);
                a.head = PipeSolver::End::External; a.tail = PipeSolver::End::External;
                b.head = PipeSolver::End::External; b.tail = PipeSolver::End::Outlet;
                const int ia = net->addPipe(a), ib = net->addPipe(b);
                const int mid = net->addNode();
                net->connect(head, ia, true);
                net->connect(mid, ia, false);
                net->connect(mid, ib, true);
                balanceNodes.push_back(mid);
            }
            else {
                PipeSolver::Parameters m = mainBase;
                m.head = PipeSolver::End::External; m.tail = PipeSolver::End::Outlet;
                net->connect(head, net->addPipe(m), true);
            }
        }
        for (size_t k = 0; k + 1 < balanceNodes.size(); ++k) {
            PipeSolver::Parameters bp = base;
            bp.sections.clear();
            bp.length = m_balanceLength;
            bp.diameter = m_balanceDiameter;
            bp.head = PipeSolver::End::External; bp.tail = PipeSolver::End::External;
            const int ib = net->addPipe(bp);
            net->connect(balanceNodes[k], ib, true);
            net->connect(balanceNodes[k + 1], ib, false);
        }
    }
    net->initialize();
    const int np = net->getPipeCount();
    m_netDm.assign(np, 0); m_netDmT.assign(np, 0); m_netDmPos.assign(np, 0);
    m_netLastT.assign(np, 293.15); m_netLastInflow.assign(np, 0); m_netMdot.assign(np, 0); m_netH.assign(np, 0);
    m_netTurb.assign(np, TurbState());
    delete m_pipe;
    m_pipe = nullptr;
    m_net = net;
}

int ExhaustSystem::pipeInletFor(int chamber) const {
    return (chamber >= 0 && chamber < (int)m_netInletOfChamber.size()) ? m_netInletOfChamber[chamber] : -1;
}

void ExhaustSystem::pipeInjectTo(int pipeIndex, double dm, double temperature) {
    if (pipeIndex < 0) return;
    double T = temperature;
    if (!GasSystem::realThermo() && T > m_pipeCoolKnee) T = m_pipeCoolKnee + (T - m_pipeCoolKnee) * m_pipeCoolEta;
    m_netDm[pipeIndex] += dm;
    if (dm > 0) { m_netDmT[pipeIndex] += dm * T; m_netDmPos[pipeIndex] += dm; }
}

double ExhaustSystem::turbulenceSample(TurbState &st, double dt) {
    double g = 0;
    for (int k = 0; k < 4; ++k) {
        m_turbRng ^= m_turbRng << 13; m_turbRng ^= m_turbRng >> 7; m_turbRng ^= m_turbRng << 17;
        g += (double)(m_turbRng >> 11) * (1.0 / 9007199254740992.0) - 0.5;
    }
    g *= std::sqrt(3.0);
    const double aHp = 1.0 / (1.0 + 2 * constants::pi * 300.0 * dt);
    const double hp = aHp * (st.hpY + g - st.hpX);
    st.hpX = g; st.hpY = hp;
    const double aLp = 1 - std::exp(-2 * constants::pi * 6000.0 * dt);
    st.lpY += aLp * (hp - st.lpY);
    const double norm = std::sqrt(0.5 / dt / (6000.0 - 300.0));
    return std::max(-3.0, std::min(3.0, st.lpY * norm));
}

void ExhaustSystem::pipeStepNetwork(double dt) {
    const double rate = 1 / dt;
    const int np = m_net->getPipeCount();
    const double cp = m_net->pipe(0).cp();
    for (int i = 0; i < np; ++i) {
        double x = m_netDm[i] * rate;
        const double T = (m_netDmPos[i] > 0) ? m_netDmT[i] / m_netDmPos[i] : m_netLastT[i];
        m_netLastT[i] = T;
        m_netDm[i] = m_netDmT[i] = m_netDmPos[i] = 0;
        if (m_pipeTurbulence * m_turbScaleStep > 0 && x != 0) {
            x += m_pipeTurbulence * m_turbScaleStep * std::abs(x) * turbulenceSample(m_netTurb[i], dt);
        }
        m_netMdot[i] = x;
        m_netH[i] = cp * T;
    }
    const double Q = m_net->advance(dt, m_netMdot.data(), m_netH.data());
    m_pipeAudioP.push_back((float)(m_net->pipe(0).ambientDensity() * (Q - m_pipeLastQ) * rate / (4 * constants::pi)));
    m_pipeAudioQ.push_back((float)Q);
    m_pipeLastQ = Q;
}

void ExhaustSystem::pipeStep(double dt) {
    if (m_net != nullptr) { pipeStepNetwork(dt); return; }
    if (m_pipe == nullptr) return;
    const double rate = 1 / dt;
    if (m_pipeLpRate != rate) {
        // 2nd-order Butterworth low-pass on the valve flow (engine step chatter).
        const double w = 2 * constants::pi * std::min(m_pipeSourceLowpass, 0.45 * rate) / rate, cw = std::cos(w), al = std::sin(w) / (2 * std::sqrt(0.5));
        const double a0 = 1 + al;
        m_pipeLp[0] = (1 - cw) / 2 / a0; m_pipeLp[1] = (1 - cw) / a0; m_pipeLp[2] = m_pipeLp[0];
        m_pipeLp[3] = -2 * cw / a0; m_pipeLp[4] = (1 - al) / a0;
        m_pipeLpRate = rate;
    }
    const double x = m_pipeDm * rate;
    double *s = m_pipeLpState;
    double mdot = m_pipeLp[0] * x + m_pipeLp[1] * s[0] + m_pipeLp[2] * s[1] - m_pipeLp[3] * s[2] - m_pipeLp[4] * s[3];
    s[1] = s[0]; s[0] = x; s[3] = s[2]; s[2] = mdot;
    // With feedback the injected flow must be exactly what left the runners this step
    // (the coupling is solved for it), so no filter there.
    if (m_pipeFeedback) mdot = x;

    if (m_pipeTurbulence * m_turbScaleStep > 0 && mdot != 0) {
        // Turbulence of the jet through the valve gap / runner on OVERRUN: a zero-mean broadband
        // fluctuation (300 Hz .. 6 kHz) proportional to the flow, so the mean flow is kept.
        // Deterministic generator: renders stay repeatable. Without combustion every cycle is the
        // same and the harmonics stood ~50 dB above the floor (a whine like a circular saw); under
        // load combustion is irregular enough and this sounded like gravel (Dominik), hence the
        // scale from the simulator (closed throttle and falling rpm only).
        double g = 0;
        for (int k = 0; k < 4; ++k) {                      // ~Gaussian from 4 uniforms
            m_turbRng ^= m_turbRng << 13; m_turbRng ^= m_turbRng >> 7; m_turbRng ^= m_turbRng << 17;
            g += (double)(m_turbRng >> 11) * (1.0 / 9007199254740992.0) - 0.5;
        }
        g *= std::sqrt(3.0);                               // unit variance
        const double aHp = 1.0 / (1.0 + 2 * constants::pi * 300.0 * dt);
        const double hp = aHp * (m_turbHpY + g - m_turbHpX);
        m_turbHpX = g; m_turbHpY = hp;
        const double aLp = 1 - std::exp(-2 * constants::pi * 6000.0 * dt);
        m_turbLpY += aLp * (hp - m_turbLpY);
        const double norm = std::sqrt(0.5 * rate / (6000.0 - 300.0));   // back to ~unit rms
        const double n = std::max(-3.0, std::min(3.0, m_turbLpY * norm));
        mdot += m_pipeTurbulence * m_turbScaleStep * std::abs(mdot) * n;
    }

    const double T = (m_pipeDmPos > 0) ? m_pipeDmT / m_pipeDmPos : m_pipeLastT;
    m_pipeLastT = T;
    m_pipeDm = m_pipeDmT = m_pipeDmPos = 0;

    const double Q = m_pipe->advance(dt, mdot, m_pipe->cp() * T);
    // Monopole at the outlet, observer 1 m away: p = rho0 / (4 pi) dQ/dt.
    m_pipeAudioP.push_back((float)(m_pipe->ambientDensity() * (Q - m_pipeLastQ) * rate / (4 * constants::pi)));
    m_pipeAudioQ.push_back((float)Q);
    m_pipeLastQ = Q;
}

void ExhaustSystem::updateTurbine(double pressureDrop, double dt) {
    // Turbine nozzle of fixed capacity plus a wastegate that only opens once the boost reaches
    // its target (a spring keeps it shut below that). (A first version adapted the nozzle to
    // ATG's backpressure model: with no boost on overrun it opened up fully and the exhaust got
    // louder than at full throttle; real turbo cars go quieter.)
    (void)pressureDrop;
    const double kTurbine = 0.2 * m_outletFlowRate;
    double open = 0;
    if (m_forcedInduction != nullptr) {
        const double target = m_forcedInduction->getTargetBoost();
        if (target > units::pressure(5.0, units::kPa)) {
            open = std::max(0.0, std::min(1.0, (m_forcedInduction->getBoost() - 0.9 * target) / (0.1 * target)));
        }
    }
    m_turbineDp += (dt / (0.1 + dt)) * (open - m_turbineDp);   // wastegate opening, ~100 ms
    m_turbineK = kTurbine * (1 + 1.5 * m_turbineDp);
}

void ExhaustSystem::takePipeAudio(std::vector<float> &pressure, std::vector<float> &volumeFlux) {
    pressure.swap(m_pipeAudioP);
    volumeFlux.swap(m_pipeAudioQ);
    m_pipeAudioP.clear();
    m_pipeAudioQ.clear();
}

void ExhaustSystem::process(double dt) {
    if (pipeFeedback()) {
        // The pipe takes the gas out: from the runners directly, or (turbo) from the turbine
        // housing, see PistonEngineSimulator::couplePipeRunners.
        if (pipeHousing() && !m_housingReady) {
            const double v = pipeTurbine() ? m_pipeTurbineVolume : m_pipeCollectorVolume;
            m_system.initialize(units::pressure(1.0, units::atm), v, units::celcius(25.0));
            m_system.setGeometry(std::cbrt(v), std::cbrt(v), 1.0, 0.0);
            m_housingReady = true;
        }
        m_flow = 0;
        return;
    }

    GasSystem::Mix airMix;
    airMix.p_fuel = 0;
    airMix.p_inert = 1.0;
    airMix.p_o2 = 0.0;

    m_atmosphere.reset(m_outletPressure, units::celcius(25.0), airMix);
    GasSystem::FlowParameters flowParams;
    flowParams.crossSectionArea_0 = m_collectorCrossSectionArea;
    flowParams.crossSectionArea_1 = units::area(10, units::m2);
    flowParams.direction_x = 1.0;
    flowParams.direction_y = 0.0;
    flowParams.dt = dt;
    flowParams.system_0 = &m_atmosphere;
    flowParams.system_1 = &m_system;
    flowParams.k_flow = m_outletFlowRate;

    m_flow = m_system.flow(flowParams);

    m_system.dissipateExcessVelocity();
    m_system.updateVelocity(dt, m_velocityDecay);
}

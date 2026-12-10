#include "../include/exhaust_system.h"

#include "../include/units.h"
#include "../include/pipe_solver.h"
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
}

void ExhaustSystem::pipeInject(double dm, double temperature) {
    double T = temperature;
    if (T > m_pipeCoolKnee) T = m_pipeCoolKnee + (T - m_pipeCoolKnee) * m_pipeCoolEta;
    m_pipeDm += dm;
    if (dm > 0) { m_pipeDmT += dm * T; m_pipeDmPos += dm; }
}

void ExhaustSystem::pipeStep(double dt) {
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

    if (m_pipeTurbulence * m_turbScale > 0 && mdot != 0) {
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
        mdot += m_pipeTurbulence * m_turbScale * std::abs(mdot) * n;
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

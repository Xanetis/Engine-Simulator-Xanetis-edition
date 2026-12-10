#include "../include/exhaust_system.h"

#include "../include/units.h"
#include "../include/pipe_solver.h"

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
        m_pipe = new PipeSolver;
        m_pipe->initialize(pp);
        m_pipeCoolKnee = params.pipeCoolKnee;
        m_pipeCoolEta = params.pipeCoolEta;
        m_pipeSourceLowpass = params.pipeSourceLowpass;
        m_pipeFeedback = params.pipePhysics >= 2;
        if (m_pipeFeedback) {
            // The collector becomes the pipe's head section: same area, short length.
            m_pipeHeadCells = std::max(1, (int)std::lround(params.pipeCollectorLength / m_pipe->getCellSize()));
            const double length = m_pipeHeadCells * m_pipe->getCellSize();
            m_system.initialize(units::pressure(1.0, units::atm), m_pipe->getArea() * length, units::celcius(25.0));
            m_system.setGeometry(length, std::sqrt(m_pipe->getArea()), 1.0, 0.0);
            m_pipe->setExtractionCells(m_pipeHeadCells);
        }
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
    const double mdot = m_pipeLp[0] * x + m_pipeLp[1] * s[0] + m_pipeLp[2] * s[1] - m_pipeLp[3] * s[2] - m_pipeLp[4] * s[3];
    s[1] = s[0]; s[0] = x; s[3] = s[2]; s[2] = mdot;

    const double T = (m_pipeDmPos > 0) ? m_pipeDmT / m_pipeDmPos : m_pipeLastT;
    m_pipeLastT = T;
    m_pipeDm = m_pipeDmT = m_pipeDmPos = 0;

    const double Q = m_pipe->advance(dt, mdot, m_pipe->cp() * T);
    // Monopole at the outlet, observer 1 m away: p = rho0 / (4 pi) dQ/dt.
    m_pipeAudioP.push_back((float)(m_pipe->ambientDensity() * (Q - m_pipeLastQ) * rate / (4 * constants::pi)));
    m_pipeAudioQ.push_back((float)Q);
    m_pipeLastQ = Q;
}

void ExhaustSystem::pipeCollectFeedback() {
    const double dn = m_system.n() - m_collN0;
    const double dE = m_system.kineticEnergy() - m_collE0;
    double T = m_collT0;
    if (dn > 1e-12 && m_collN0 > 0) {
        // Engine-sim moves internal energy per mole of the source: dE / dn gives the
        // temperature of the gas that came in (same per-mole heat capacity as the collector).
        const double perMolPerK = m_collE0 / (m_collN0 * m_collT0);
        T = std::max(200.0, std::min(4000.0, dE / (dn * perMolPerK)));
    }
    pipeInject(dn * units::AirMolecularMass, T);
}

void ExhaustSystem::takePipeAudio(std::vector<float> &pressure, std::vector<float> &volumeFlux) {
    pressure.swap(m_pipeAudioP);
    volumeFlux.swap(m_pipeAudioQ);
    m_pipeAudioP.clear();
    m_pipeAudioQ.clear();
}

void ExhaustSystem::process(double dt) {
    if (pipeFeedback()) {
        // Mirror the pipe head: the runners flow against the pipe's pressure this step.
        double p, T;
        m_pipe->headAverage(m_pipeHeadCells, p, T);
        GasSystem::Mix exhaustMix;
        exhaustMix.p_fuel = 0;
        exhaustMix.p_inert = 1.0;
        exhaustMix.p_o2 = 0.0;
        m_system.reset(p, T, exhaustMix);
        m_collN0 = m_system.n();
        m_collE0 = m_system.kineticEnergy();
        m_collT0 = T;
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

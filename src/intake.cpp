#include "../include/intake.h"

#include "../include/units.h"
#include "../include/pipe_solver.h"

#include <cmath>

Intake::Intake() {
    m_inputFlowK = 0;
    m_idleFlowK = 0;
    m_flow = 0;
    m_throttle = 1.0;
    m_idleThrottlePlatePosition = 0.0;
    m_crossSectionArea = 0.0;
    m_flowRate = 0;
    m_totalFuelInjected = 0;
    m_molecularAfr = 0;
    m_runnerLength = 0;
}

Intake::~Intake() {
    /* void */
}

void Intake::initialize(Parameters &params) {
    const double width = std::sqrt(params.CrossSectionArea);
    m_system.initialize(
        units::pressure(1.0, units::atm),
        params.volume,
        units::celcius(25.0));
    m_system.setGeometry(
        width,
        params.volume / params.CrossSectionArea,
        1.0,
        0.0);

    m_atmosphere.initialize(
        units::pressure(1.0, units::atm),
        units::volume(1000.0, units::m3),
        units::celcius(25.0));
    m_atmosphere.setGeometry(
        units::distance(100.0, units::m),
        units::distance(100.0, units::m),
        1.0,
        0.0);

    m_inputFlowK = params.InputFlowK;
    m_molecularAfr = params.MolecularAfr;
    m_idleFlowK = params.IdleFlowK;
    m_idleThrottlePlatePosition = params.IdleThrottlePlatePosition;
    m_runnerLength = params.RunnerLength;
    m_crossSectionArea = params.CrossSectionArea;
    m_velocityDecay = params.VelocityDecay;
    m_runnerFlowRate = params.RunnerFlowRate;
    m_physicsRunners = params.PhysicsRunners > 0.5;
    m_runnerDiameter = params.RunnerDiameter;
}

void Intake::destroy() {
    for (PipeSolver *p : m_runnerPipes) delete p;
    m_runnerPipes.clear();
    m_runnerPipeCount = 0;
}

void Intake::buildRunnerPipe(int chamber, double length, double area) {
    if (chamber < 0 || area <= 0) return;
    if ((int)m_runnerPipes.size() <= chamber) {
        m_runnerPipes.resize(chamber + 1, nullptr);
        m_slugN.resize(chamber + 1, 0.0);
        m_lastInflow.resize(chamber + 1, 0.0);
        m_slugMix.resize(chamber + 1, GasSystem::Mix());
        m_phase.resize(chamber + 1);
    }
    PipeSolver::Parameters p;
    p.length = std::max(0.05, length);
    p.diameter = (m_runnerDiameter > 0) ? m_runnerDiameter : std::sqrt(4 * area / constants::pi);
    p.dx = std::min(0.015, p.length / 6);
    p.gamma = 1.4;
    p.R = 287.0;
    p.ambientPressure = m_system.pressure();
    p.ambientTemperature = m_system.temperature();
    p.wallTemperature = 320.0;
    p.head = PipeSolver::End::Inlet;      // the valve end (coupled to the port volume)
    p.tail = PipeSolver::End::Outlet;     // the bellmouth in the plenum
    PipeSolver *pipe = new PipeSolver;
    pipe->initialize(p);
    delete m_runnerPipes[chamber];
    m_runnerPipes[chamber] = pipe;
    m_slugN[chamber] = 0;
    m_lastInflow[chamber] = 0;
    m_slugMix[chamber] = m_system.mix();
    m_runnerPipeCount = 0;
    for (PipeSolver *q : m_runnerPipes) if (q != nullptr) ++m_runnerPipeCount;
}

PipeSolver *Intake::getRunnerPipe(int chamber) const {
    return (chamber >= 0 && chamber < (int)m_runnerPipes.size()) ? m_runnerPipes[chamber] : nullptr;
}

GasSystem::Mix Intake::carburettedMix() const {
    const bool real = GasSystem::realThermo();
    const double o2InAir = real ? 0.21 : 0.25;
    const double ideal_afr = real ? (m_molecularAfr / 1.15) / o2InAir : 0.8 * m_molecularAfr * 4;
    const double p_air = ideal_afr / (1 + ideal_afr);
    GasSystem::Mix m;
    m.p_fuel = 1 - p_air;
    m.p_inert = p_air * (1 - o2InAir);
    m.p_o2 = p_air * o2InAir;
    return m;
}

void Intake::process(double dt) {
    // C5 (Xan & Claude): with the realistic cylinder model, air is 21% O2 (ATG: 25%, which
    // carries ~19% more oxygen and energy per mol) and the carburetted mixture is lambda 0.87.
    const bool real = GasSystem::realThermo();
    const double o2InAir = real ? 0.21 : 0.25;
    const double ideal_afr = real ? (m_molecularAfr / 1.15) / o2InAir : 0.8 * m_molecularAfr * 4;
    const double current_afr = (m_system.mix().p_o2 + m_system.mix().p_inert) / m_system.mix().p_fuel;

    const double p_air = ideal_afr / (1 + ideal_afr);
    GasSystem::Mix fuelAirMix;
    fuelAirMix.p_fuel = 1 - p_air;
    fuelAirMix.p_inert = p_air * (1 - o2InAir);
    fuelAirMix.p_o2 = p_air * o2InAir;

    const double idle_afr = 2.0;
    const double p_idle_air = idle_afr / (1 + idle_afr);
    GasSystem::Mix fuelMix;
    fuelMix.p_fuel = (1.0 - p_idle_air);
    fuelMix.p_inert = p_idle_air * (1 - o2InAir);
    fuelMix.p_o2 = p_idle_air * o2InAir;

    const double throttle = getThrottlePlatePosition();
    const double flowAttenuation = std::cos(throttle * constants::pi / 2);

    GasSystem::FlowParameters flowParams;
    flowParams.crossSectionArea_0 = units::area(10, units::m2);
    flowParams.crossSectionArea_1 = m_crossSectionArea;
    flowParams.direction_x = 0.0;
    flowParams.direction_y = -1.0;
    flowParams.dt = dt;

    m_atmosphere.reset(m_inletPressure, m_chargeTemperature, fuelAirMix);
    flowParams.system_0 = &m_atmosphere;
    flowParams.system_1 = &m_system;
    flowParams.k_flow = flowAttenuation * m_inputFlowK;
    m_flow = m_system.flow(flowParams);

    m_atmosphere.reset(m_inletPressure, m_chargeTemperature, fuelMix);
    flowParams.system_0 = &m_atmosphere;
    flowParams.system_1 = &m_system;
    flowParams.k_flow = m_idleFlowK;
    const double idleCircuitFlow = m_system.flow(flowParams);

    m_system.dissipateExcessVelocity();
    m_system.updateVelocity(dt, m_velocityDecay);

    if (m_flow > 0) {
        m_totalFuelInjected += fuelAirMix.p_fuel * m_flow;
    }

    if (idleCircuitFlow > 0) {
        m_totalFuelInjected += fuelMix.p_fuel * idleCircuitFlow;
    }
}

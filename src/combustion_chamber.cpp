#include "../include/combustion_chamber.h"

#include "../include/constants.h"
#include "../include/units.h"
#include "../include/piston.h"
#include "../include/connecting_rod.h"
#include "../include/utilities.h"
#include "../include/exhaust_system.h"
#include "../include/cylinder_bank.h"
#include "../include/engine.h"
#include "../include/crankshaft.h"

#include <algorithm>
#include <cmath>

CombustionChamber::CombustionChamber() {
    m_crankcasePressure = 0.0;
    m_piston = nullptr;
    m_head = nullptr;
    m_engine = nullptr;
    m_pistonSpeed = nullptr;
    m_pressure = nullptr;
    m_lit = false;
    m_litLastFrame = false;
    m_peakTemperature = 0;

    m_meanPistonSpeedToTurbulence = nullptr;
    m_nBurntFuel = 0;

    m_manifoldToRunnerFlowRate = 0;
    m_primaryToCollectorFlowRate = 0;
    m_cylinderWidthApproximation = 0;
    m_cylinderCrossSectionSurfaceArea = 0;

    m_lastTimestepTotalExhaustFlow = 0;
    m_lastTimestepTotalIntakeFlow = 0;
    m_exhaustFlow = 0;
    m_exhaustFlowRate = 0;
    m_intakeFlowRate = 0;

    m_fuel = nullptr;
}

CombustionChamber::~CombustionChamber() {
    assert(m_pistonSpeed == nullptr);
    assert(m_pressure == nullptr);
}

void CombustionChamber::initialize(const Parameters &params) {
    m_piston = params.Piston;
    m_head = params.Head;
    m_fuel = params.Fuel;
    m_crankcasePressure = params.CrankcasePressure;
    m_meanPistonSpeedToTurbulence = params.MeanPistonSpeedToTurbulence;

    m_pistonSpeed = new double[StateSamples];
    m_pressure = new double[StateSamples];
    for (int i = 0; i < StateSamples; ++i) {
        m_pistonSpeed[i] = 0;
        m_pressure[i] = 0;
    }

    Intake *intake = m_head->getIntake(m_piston->getCylinderIndex());
    ExhaustSystem *exhaust = m_head->getExhaustSystem(m_piston->getCylinderIndex());

    m_manifoldToRunnerFlowRate = intake->getRunnerFlowRate();
    m_primaryToCollectorFlowRate = exhaust->getPrimaryFlowRate();

    const double bore_r = m_head->getCylinderBank()->getBore() / 2.0;
    m_cylinderCrossSectionSurfaceArea = constants::pi * bore_r * bore_r;
    m_cylinderWidthApproximation = std::sqrt(m_cylinderCrossSectionSurfaceArea);

    const double height = getVolume() / m_cylinderCrossSectionSurfaceArea;
    m_system.setGeometry(
        m_cylinderWidthApproximation,
        height,
        1.0,
        0.0);

    const double intakeRunnerCrossSection = m_head->getIntakeRunnerCrossSectionArea();
    const double intakeRunnerWidth = std::sqrt(intakeRunnerCrossSection);
    const double manifoldRunnerLength = intake->getRunnerLength();
    const double manifoldRunnerVolume = intakeRunnerCrossSection * manifoldRunnerLength;
    const double totalIntakeRunnerVolume = m_head->getIntakeRunnerVolume() + manifoldRunnerVolume;
    const double overallIntakeRunnerLength = totalIntakeRunnerVolume / intakeRunnerCrossSection;
    m_intakeRunnerAndManifold.initialize(
        units::pressure(1.0, units::atm),
        totalIntakeRunnerVolume,
        units::celcius(25.0));
    m_intakeRunnerAndManifold.setGeometry(
        overallIntakeRunnerLength,
        intakeRunnerWidth,
        1.0,
        0.0);

    const double exhaustRunnerCrossSection = m_head->getExhaustRunnerCrossSectionArea();
    const double exhaustRunnerWidth = std::sqrt(exhaustRunnerCrossSection);
    const double exhaustTubeLength =
        exhaust->getPrimaryTubeLength() + m_head->getHeaderPrimaryLength(m_piston->getCylinderIndex());
    const double exhaustTubeVolume = exhaustRunnerCrossSection * exhaustTubeLength;
    const double totalExhaustRunnerVolume = m_head->getExhaustRunnerVolume() + exhaustTubeVolume;
    const double overallExhaustRunnerLength = totalExhaustRunnerVolume / exhaustRunnerCrossSection;
    m_exhaustRunnerAndPrimary.initialize(
        units::pressure(1.0, units::atm),
        totalExhaustRunnerVolume,
        units::celcius(25.0));
    m_exhaustRunnerAndPrimary.setGeometry(
        overallExhaustRunnerLength,
        exhaustRunnerWidth,
        1.0,
        0.0);
}

void CombustionChamber::destroy() {
    if (m_pistonSpeed != nullptr) delete[] m_pistonSpeed;
    if (m_pressure != nullptr) delete[] m_pressure;

    m_pistonSpeed = nullptr;
    m_pressure = nullptr;
}

double CombustionChamber::getVolume() const {
    const double combustionPortVolume = m_head->getCombustionChamberVolume();
    const CylinderBank *bank = m_head->getCylinderBank();

    const double area = bank->boreSurfaceArea();
    const double s =
        m_piston->relativeX() * bank->getDx()
        + m_piston->relativeY() * bank->getDy();
    const double sweep =
        area * (bank->getDeckHeight() - s - m_piston->getCompressionHeight());

    return sweep + combustionPortVolume - m_piston->getDisplacement();
}

double CombustionChamber::pistonSpeed() const {
    const CylinderBank *bank = m_head->getCylinderBank();
    return
        m_piston->m_body.v_x * bank->getDx()
        + m_piston->m_body.v_y * bank->getDy();
}

double CombustionChamber::calculateMeanPistonSpeed() const {
    double avg = 0;
    for (int i = 0; i < StateSamples; ++i) {
        avg += m_pistonSpeed[i];
    }

    avg /= StateSamples;
    return avg;
}

double CombustionChamber::calculateFiringPressure() const {
    double firingPressure = 0;
    for (int i = 0; i < StateSamples; ++i) {
        if (m_pressure[i] > firingPressure) {
            firingPressure = m_pressure[i];
        }
    }

    return firingPressure;
}

bool CombustionChamber::popLitLastFrame() {
    const bool lit = m_litLastFrame;
    m_litLastFrame = false;

    return lit;
}

void CombustionChamber::ignite() {
    if (!m_lit) {
        if (m_system.mix().p_fuel == 0) return;

        const double afr = m_system.mix().p_o2 / m_system.mix().p_fuel;
        const double equivalenceRatio = afr / m_fuel->getMolecularAfr();
        if (equivalenceRatio < 0.5) return;
        else if (equivalenceRatio > 1.9) return;

        const double idealInert = m_system.mix().p_o2 / 0.7;
        const double dilution = (m_system.mix().p_inert / idealInert) - 1;

        m_flameEvent.lastVolume = getVolume();
        m_flameEvent.travel_x = 0;
        m_flameEvent.travel_y = 0;
        m_flameEvent.lit_n = 0;
        m_flameEvent.total_n = m_system.n();
        m_flameEvent.percentageLit = 0;
        m_flameEvent.globalMix = m_system.mix();
        m_lit = true;
        m_litLastFrame = true;

        const double randomness =
            m_fuel->getBurningEfficiencyRandomness();
        const double lowEfficiencyAttenuation =
            m_fuel->getLowEfficiencyAttenuation();
        const double maxBurningEfficiency =
            m_fuel->getMaxBurningEfficiency();
        const double maxTurbulenceEffect =
            m_fuel->getMaxTurbulenceEffect();
        const double maxDilutionEffect =
            m_fuel->getMaxDilutionEffect();

        const double turbulence =
            m_meanPistonSpeedToTurbulence->sampleTriangle(
                calculateMeanPistonSpeed());
        const double mixingFactor =
            1.0 - (
                clamp(turbulence / maxTurbulenceEffect)
                * clamp(1 - dilution / maxDilutionEffect));
        const double rand_s =
            lowEfficiencyAttenuation
            * ((1 - randomness) + randomness * ((double)rand() / RAND_MAX));
        const double efficiencyAttenuation =
            (mixingFactor * rand_s + (1 - mixingFactor));
        m_flameEvent.efficiency =
            efficiencyAttenuation * maxBurningEfficiency;
        m_flameEvent.flameSpeed = m_fuel->flameSpeed(
            turbulence,
            afr,
            m_system.temperature(),
            m_system.pressure(),
            calculateFiringPressure(),
            units::pressure(160, units::psi));

        m_lastCyclePeak = m_cyclePeak;
        m_cyclePeak = 0;

        if (GasSystem::realThermo()) {
            // C4 (Xan & Claude): Wiebe burn, duration from the turbulent flame:
            // tau_b = K B / (u' + S_L) (S_L,ref / S_L)^0.3, u' = 0.5 mean piston speed, S_L at
            // the spark (lambda, T, p) reduced by the residual gas (Metghalchi-Keck).
            const Crankshaft *crank = m_piston->getRod()->getCrankshaft();
            const double rpm = (m_engine != nullptr) ? std::abs(m_engine->getRpm()) : 0.0;
            const double Sp = (crank != nullptr) ? 4 * crank->getThrow() * rpm / 60 : 0.0;
            const double u = 0.5 * (Sp + 1.4);     // + charge motion (as in Hohenberg)
            const double xr = GasSystem::burnedFraction(m_system.mix());
            const double SL0 = std::max(0.05, m_fuel->laminarBurningVelocity(afr, m_system.temperature(), m_system.pressure()));
            // Metghalchi-Keck holds to x_r ~ 0.3; floor at 15% beyond.
            const double SL = SL0 * std::max(0.15, 1 - 2.06 * std::pow(xr, 0.77));
            const double bore = m_head->getCylinderBank()->getBore();
            double tau = 0.14 * bore / (u + SL) * std::pow(0.8 / SL, 0.3);
            // Cycle-to-cycle variation, more with residual gas.
            const double sigma = std::min(0.3, 0.05 + 0.5 * xr);
            const double g = 2.0 * (((double)rand() + (double)rand() + (double)rand()) / RAND_MAX - 1.5);
            const double tauMean = tau;
            tau *= std::max(0.5, 1 + sigma * g);
            m_flameEvent.burnTime = tau;
            m_flameEvent.elapsed = 0;
            m_flameEvent.xb = 0;
            m_flameEvent.efficiency = 0.98;
            m_flameEvent.flameSpeed = u + SL;
            // Auto MBT: CA50 at 8 deg after TDC; CA50 is at 0.517 of the burn duration.
            if (m_engine != nullptr && rpm > 300) {
                const double omegaDeg = rpm * 6.0;     // deg/s
                const double adv = 0.517 * tauMean * omegaDeg - 8.0;
                m_engine->getIgnitionModule()->feedAutoAdvance(
                    units::angle(std::max(0.0, std::min(50.0, adv)), units::deg));
            }
        }
    }
}

void CombustionChamber::update(double dt) {
    m_system.setVolume(getVolume());

    updateCycleStates();

    m_intakeFlowRate = m_head->intakeFlowRate(m_piston->getCylinderIndex());
    m_exhaustFlowRate = m_head->exhaustFlowRate(m_piston->getCylinderIndex());
}

void CombustionChamber::flow(double dt) {
    if (m_system.temperature() > m_peakTemperature) {
        m_peakTemperature = m_system.temperature();
    }
    m_cyclePeak = std::max(m_cyclePeak, m_system.pressure());

    const double volume = getVolume();
    const double cylinderHeight = volume / m_cylinderCrossSectionSurfaceArea;
    const double cylinderSurfaceArea =
        cylinderHeight * constants::pi * m_head->getCylinderBank()->getBore()
        + m_cylinderCrossSectionSurfaceArea * 2;

    if (GasSystem::realThermo()) {
        // C3 (Xan & Claude): Hohenberg wall heat transfer; head and piston with their shape
        // count as 2.3 bore areas, walls at 450 K, mean piston speed from rpm and stroke.
        const double T = m_system.temperature(), p = m_system.pressure();
        if (T > 0 && p > 0 && volume > 0) {
            const Crankshaft *crank = m_piston->getRod()->getCrankshaft();
            const double Sp = (crank != nullptr && m_engine != nullptr)
                ? 4 * crank->getThrow() * std::abs(m_engine->getRpm()) / 60 : 0.0;
            // (Coefficient refreshed every 4th fluid step: it changes slowly, pow is costly.)
            if ((m_heatStep++ & 3) == 0 || m_hCyl <= 0) {
                m_hCyl = 130.0 * std::exp(-0.06 * std::log(volume) + 0.8 * std::log(p / 1e5)
                    - 0.4 * std::log(T) + 0.8 * std::log(Sp + 1.4));
            }
            const double h = m_hCyl;
            const double area = cylinderHeight * constants::pi * m_head->getCylinderBank()->getBore()
                + 2.3 * m_cylinderCrossSectionSurfaceArea;
            const double cv = constants::R * (GasSystem::thermoA(m_system.mix()) + GasSystem::thermoB(m_system.mix()) * T);
            double q = h * area * (T - 450.0) * dt;
            const double qMax = 0.5 * std::abs(T - 450.0) * m_system.n() * cv;
            q = std::max(-qMax, std::min(qMax, q));
            m_system.changeEnergy(-q);
            m_heatLossCyl += q;
        }
    }
    else {
        const double dT = units::celcius(90.0) - m_system.temperature();
        m_system.changeEnergy(dT * cylinderSurfaceArea * 100 * dt);
    }
    m_system.flow(m_piston->getBlowbyK(), dt, m_crankcasePressure, units::celcius(25.0));

    Intake *intake = m_head->getIntake(m_piston->getCylinderIndex());
    ExhaustSystem *exhaust = m_head->getExhaustSystem(m_piston->getCylinderIndex());

    const double start_n = m_system.n();

    GasSystem::FlowParameters flowParams;
    flowParams.dt = dt;

    flowParams.k_flow = m_manifoldToRunnerFlowRate;
    flowParams.crossSectionArea_0 = intake->getPlenumCrossSectionArea();
    flowParams.crossSectionArea_1 = m_head->getIntakeRunnerCrossSectionArea();
    flowParams.direction_x = 1.0;
    flowParams.direction_y = 0.0;
    flowParams.system_0 = &intake->m_system;
    flowParams.system_1 = &m_intakeRunnerAndManifold;
    // With runner pipes (Xan & Claude) the plenum feeds the port through the pipe instead.
    if (!intake->hasRunnerPipes()) GasSystem::flow(flowParams);

    m_intakeRunnerAndManifold.dissipateExcessVelocity();

    flowParams.k_flow = m_intakeFlowRate;
    flowParams.crossSectionArea_0 = m_head->getIntakeRunnerCrossSectionArea();
    flowParams.crossSectionArea_1 = volume / cylinderHeight;
    flowParams.direction_x = 1.0;
    flowParams.direction_y = 0.0;
    flowParams.system_0 = &m_intakeRunnerAndManifold;
    flowParams.system_1 = &m_system;
    const double runnerE_perMol = m_intakeRunnerAndManifold.kineticEnergyPerMol();
    const double cylE_perMol = m_system.kineticEnergyPerMol();
    const double intakeFlow = GasSystem::flow(flowParams);

    if (exhaust->pipeFeedback()) {
        if (intakeFlow < 0) {
            // Reversion: cylinder gas enters the runner and is held as a slug at the valve.
            m_revN += -intakeFlow;
            m_revE += -intakeFlow * cylE_perMol;
        }
        else if (intakeFlow > 0 && m_revN > 0) {
            // The slug returns first: correct the energy GasSystem::flow moved at the
            // runner's mean energy per mol.
            const double nR = m_intakeRunnerAndManifold.n() + intakeFlow;     // before the flow
            const double ER = runnerE_perMol * nR;
            const double nS = std::min(m_revN, 0.9 * nR);
            const double eS = m_revE / m_revN;
            const double eF = (nR - nS > 1e-12) ? std::max(0.0, (ER - nS * eS) / (nR - nS)) : eS;
            const double dS = std::min(intakeFlow, nS);
            // Per-mol energy a transfer carries for gas with internal energy e per mol.
            const GasSystem::Mix runnerMix = m_intakeRunnerAndManifold.mix();
            auto carried = [&runnerMix](double e) {
                if (!GasSystem::enthalpyFlow()) return e;
                const double T = GasSystem::realThermo()
                    ? GasSystem::realTemperature(e, runnerMix) : e / (2.5 * constants::R);
                return e + constants::R * T;
            };
            const double actual = dS * carried(eS) + (intakeFlow - dS) * carried(eF);
            const double dE = actual - intakeFlow * carried(runnerE_perMol);
            m_intakeRunnerAndManifold.changeEnergy(-dE);
            m_system.changeEnergy(dE);
            m_revN = nS - dS;
            m_revE = m_revN * eS;
        }
        if (m_revN > 0.9 * m_intakeRunnerAndManifold.n()) {
            const double s = 0.9 * m_intakeRunnerAndManifold.n() / m_revN;
            m_revN *= s; m_revE *= s;
        }
    }

    m_intakeRunnerAndManifold.dissipateExcessVelocity();
    m_system.dissipateExcessVelocity();

    flowParams.k_flow = m_exhaustFlowRate;
    flowParams.crossSectionArea_0 = volume / cylinderHeight;
    flowParams.crossSectionArea_1 = m_head->getExhaustRunnerCrossSectionArea();
    flowParams.direction_x = 1.0;
    flowParams.direction_y = 0.0;
    flowParams.system_0 = &m_system;
    flowParams.system_1 = &m_exhaustRunnerAndPrimary;
    const double exhaustFlow = GasSystem::flow(flowParams);

    if (GasSystem::realThermo()) {
        // C3: exhaust port heat loss with the valve flow of this step, walls at 500 K. The head
        // port (its runner volume as a tube of the runner cross-section) has Nu = 0.258 Re^0.8;
        // the rest of this volume (the primary tube when there is no pipe) fully developed
        // pipe flow, Nu = 0.023 Re^0.8 Pr^0.4 (Pr ~ 0.7).
        GasSystem &port = m_exhaustRunnerAndPrimary;
        const double A = m_head->getExhaustRunnerCrossSectionArea();
        const double T = port.temperature();
        if (A > 0 && T > 0 && port.n() > 0) {
            const double D = std::sqrt(4 * A / constants::pi);
            const double headVolume = std::min(port.volume(), m_head->getExhaustRunnerVolume());
            const double tubeVolume = std::max(0.0, port.volume() - headVolume);
            const double mdot = std::abs(exhaustFlow) * units::AirMolecularMass / dt;
            if (((m_heatStep - 1) & 3) == 0 || m_hAPort <= 0) {
                const double lt = std::log(T / 273.0);
                const double mu = 1.716e-5 * std::exp(0.7 * lt), k = 0.0241 * std::exp(0.8 * lt);
                const double Re = (mdot / A) * D / mu;
                const double Re08 = (Re > 1) ? std::exp(0.8 * std::log(Re)) : 1.0;
                m_hAPort = std::max(50.0, 0.258 * Re08 * k / D) * constants::pi * D * headVolume / A
                    + std::max(20.0, 0.0199 * Re08 * k / D) * constants::pi * D * tubeVolume / A;
            }
            const double hA = m_hAPort;
            const double cv = constants::R * (GasSystem::thermoA(port.mix()) + GasSystem::thermoB(port.mix()) * T);
            double q = hA * (T - 500.0) * dt;
            const double qMax = 0.5 * std::abs(T - 500.0) * port.n() * cv;
            q = std::max(-qMax, std::min(qMax, q));
            port.changeEnergy(-q);
            m_heatLossPort += q;
        }
    }

    m_system.dissipateExcessVelocity();
    m_exhaustRunnerAndPrimary.dissipateExcessVelocity();

    flowParams.k_flow = m_primaryToCollectorFlowRate;
    flowParams.crossSectionArea_0 = m_head->getExhaustRunnerCrossSectionArea();
    flowParams.crossSectionArea_1 = exhaust->getCollectorCrossSectionArea();
    flowParams.direction_x = 1.0;
    flowParams.direction_y = 0.0;
    flowParams.system_0 = &m_exhaustRunnerAndPrimary;
    flowParams.system_1 = exhaust->getSystem();
    // pipe_physics 2 (Xan & Claude): the runner flows into the pipe instead, solved for all
    // cylinders of this exhaust together in PistonEngineSimulator::simulateStep_.
    if (!exhaust->pipeFeedback()) GasSystem::flow(flowParams);

    m_intakeRunnerAndManifold.updateVelocity(dt, intake->getVelocityDecay());
    m_system.updateVelocity(dt, 0.5);
    m_exhaustRunnerAndPrimary.updateVelocity(dt, exhaust->getVelocityDecay());

    if (std::abs(intakeFlow) > 1E-9 && m_lit) {
        m_lit = false;
    }

    m_exhaustFlow = exhaustFlow;
    m_lastTimestepTotalExhaustFlow += exhaustFlow;
    m_lastTimestepTotalIntakeFlow += intakeFlow;

    if (m_lit && GasSystem::realThermo()) {
        FlameEvent &f = m_flameEvent;
        f.elapsed += dt;
        const double r = (f.burnTime > 0) ? f.elapsed / f.burnTime : 10.0;
        const double x = 1 - std::exp(-5.0 * r * r * r);
        const double dx = x - f.xb;
        if (dx > 0) {
            const double n = dx * f.total_n;
            const double fuelBurned = m_system.react(n * f.efficiency, f.globalMix);
            const double massFuelBurned = fuelBurned * m_fuel->getMolecularMass();
            m_system.changeEnergy(massFuelBurned * m_fuel->getEnergyDensity());
            f.lit_n += n;
            f.percentageLit = x;
            m_nBurntFuel += massFuelBurned;
        }
        f.xb = x;
        if (x > 0.999) m_lit = false;
    }
    else if (m_lit) {
        CylinderBank *bank = m_head->getCylinderBank();
        const double totalTravel_x = bank->getBore() / 2;
        const double totalTravel_y = volume / bank->boreSurfaceArea();
        const double expansion = volume / m_flameEvent.lastVolume;
        const double lastTravel_x = m_flameEvent.travel_x;
        const double lastTravel_y = m_flameEvent.travel_y * expansion;
        const double flameSpeed = m_flameEvent.flameSpeed;

        m_flameEvent.travel_x =
            std::fmin(lastTravel_x + dt * flameSpeed, totalTravel_x);
        m_flameEvent.travel_y =
            std::fmin(lastTravel_y + dt * flameSpeed, totalTravel_y);

        if (lastTravel_x < m_flameEvent.travel_x || lastTravel_y < m_flameEvent.travel_y) {
            const double burnedVolume =
                m_flameEvent.travel_x * m_flameEvent.travel_x
                * constants::pi * m_flameEvent.travel_y;
            const double prevBurnedVolume =
                lastTravel_x * lastTravel_x * constants::pi * lastTravel_y;
            const double litVolume = burnedVolume - prevBurnedVolume;
            const double n = (litVolume / volume) * m_system.n();

            const double fuelBurned =
                m_system.react(n * m_flameEvent.efficiency, m_flameEvent.globalMix);
            const double massFuelBurned = fuelBurned * m_fuel->getMolecularMass();
            m_system.changeEnergy(
                massFuelBurned * m_fuel->getEnergyDensity());

            m_flameEvent.lit_n += n;
            m_flameEvent.percentageLit += litVolume / volume;

            m_nBurntFuel += massFuelBurned;
        }
        else {
            m_lit = false;
        }

        m_flameEvent.lastVolume = volume;
    }
}

double CombustionChamber::lastEventAfr() const {
    const double totalFuel = m_flameEvent.globalMix.p_fuel * m_flameEvent.total_n;
    const double totalOxygen = m_flameEvent.globalMix.p_o2 * m_flameEvent.total_n;
    const double totalInert = m_flameEvent.globalMix.p_inert * m_flameEvent.total_n;

    constexpr double octaneMolarMass = units::mass(114.23, units::g);
    constexpr double oxygenMolarMass = units::mass(31.9988, units::g);
    constexpr double nitrogenMolarMass = units::mass(28.014, units::g);

    if (totalFuel == 0) return 0;
    else {
        return
            (oxygenMolarMass * totalOxygen + totalInert * nitrogenMolarMass)
            / (totalFuel * octaneMolarMass);
    }
}

double CombustionChamber::calculateFrictionForce(double v_s) const {
    const double cylinderWallForce = m_piston->calculateCylinderWallForce();

    const double F_coul = m_frictionModel.frictionCoeff * cylinderWallForce;
    const double v_st = m_frictionModel.breakawayFrictionVelocity * constants::root_2;
    const double v_coul = m_frictionModel.breakawayFrictionVelocity / 10;
    const double F_brk = m_frictionModel.breakawayFriction;
    const double v = std::abs(v_s);

    const double F_0 = constants::root_2 * constants::e * (F_brk - F_coul);
    const double F_1 = v / v_st;
    const double F_2 = std::exp(-F_1 * F_1) * F_1;
    const double F_3 = F_coul * std::tanh(v / v_coul);
    const double F_4 = m_frictionModel.viscousFrictionCoefficient * v;

    return F_0 * F_2 + F_3 + F_4;
}

void CombustionChamber::updateCycleStates() {
    double crankAngle = m_engine->getOutputCrankshaft()->getCycleAngle();
    if (std::isnan(crankAngle) || std::isinf(crankAngle)) {
        crankAngle = 0.0;
    }

    const int i = (int)std::round((crankAngle / (4 * constants::pi)) * (StateSamples - 1.0));

    m_pistonSpeed[i] = std::abs(pistonSpeed());
    m_pressure[i] = m_system.pressure();
}

void CombustionChamber::apply(atg_scs::SystemState *system) {
    CylinderBank *bank = m_head->getCylinderBank();
    const double area = (bank->getBore() * bank->getBore() / 4.0) * constants::pi;
    const double v_x = system->v_x[m_piston->m_body.index];
    const double v_y = system->v_y[m_piston->m_body.index];

    const double v_s =
        v_x * bank->getDx() + v_y * bank->getDy();

    const double pressureDifferential = m_system.pressure() - m_crankcasePressure;
    const double force = -area * pressureDifferential;

    if (std::isnan(force) || std::isinf(force)) {
        assert(false);
    }

    constexpr double limit = 1E-3;
    const double abs_v_s = std::fmin(std::abs(v_s), limit);
    const double attenuation = abs_v_s / limit;

    double F = calculateFrictionForce(v_s) * attenuation;
    if (GasSystem::realThermo()) {
        // C5 (Xan & Claude): whole-engine friction from a correlation of real engines,
        // FMEP = 0.4 + 0.005 p_max + 0.09 Sp [bar, m/s], less what the crankshaft friction torque
        // already takes, as a Coulomb force on the piston (work per cycle = FMEP Vd: the piston
        // travels 4 strokes, so F0 = FMEP A / 4), smoothed near standstill.
        const Crankshaft *crank = m_piston->getRod()->getCrankshaft();
        const double thr = (crank != nullptr) ? crank->getThrow() : 0.0;
        const double rpm = (m_engine != nullptr) ? std::abs(m_engine->getRpm()) : 0.0;
        const double Sp = 4 * thr * rpm / 60;
        const double pmax = std::max(m_lastCyclePeak, m_system.pressure()) / 1e5;
        double fmep = 0.4 + 0.005 * pmax + 0.09 * Sp;        // [bar]
        if (crank != nullptr && m_engine != nullptr && thr > 0) {
            const double vdTotal = area * 2 * thr * m_engine->getCylinderCount();
            fmep -= 4 * constants::pi * crank->getFrictionTorque() / vdTotal / 1e5;
        }
        F = std::max(0.0, fmep) * 1e5 * area / 4 * std::tanh(std::abs(v_s) / 0.1);
    }
    const double F_fric = (v_s > 0)
        ? -F
        : F;

    system->applyForce(
        0.0,
        0.0,
        (force + F_fric) * bank->getDx(),
        (force + F_fric) * bank->getDy(),
        m_piston->m_body.index);
}

double CombustionChamber::getFrictionForce() const {
    CylinderBank *bank = m_head->getCylinderBank();
    const double v_x = m_piston->m_body.v_x;
    const double v_y = m_piston->m_body.v_y;

    const double v_s =
        v_x * bank->getDx() + v_y * bank->getDy();

    return calculateFrictionForce(v_s);
}

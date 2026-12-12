#ifndef ATG_ENGINE_SIM_GAS_SYSTEM_H
#define ATG_ENGINE_SIM_GAS_SYSTEM_H

#include "constants.h"
#include "units.h"

#include <cfloat>
#include <cmath>

class GasSystem {
    public:
        struct Mix {
            double p_fuel = 0.0;
            double p_inert = 1.0;
            double p_o2 = 0.0;
        };

        struct State {
            double n_mol = 0.0;
            double E_k = 0.0;
            double V = 0.0;
            double momentum[2] = { 0.0, 0.0 };

            Mix mix;
        };

        struct FlowParameters {
            double k_flow;
            double dt;
            double direction_x, direction_y;
            double crossSectionArea_0, crossSectionArea_1;
            GasSystem *system_0, *system_1;
        };

    public:
        GasSystem() { /* void */ }
        ~GasSystem() { /* void */ }

        void setGeometry(double width, double height, double dx, double dy);
        void initialize(double P, double V, double T, const Mix &mix = {}, int degreesOfFreedom = 5);
        void reset(double P, double T, const Mix &mix = {});

        void setVolume(double V);
        void setN(double n);

        void changeVolume(double dV);
        void changePressure(double pressure);
        void changeTemperature(double dT);
        void changeTemperature(double dT, double n);
        void changeEnergy(double dE);
        void changeMix(const Mix &mix);
        void injectFuel(double n);

        double react(double n, const Mix &mix);
        static double flowConstant(double flowRate, double P, double pressureDrop, double T, double hcr);
        static double k_28inH2O(double flowRateScfm);
        static double k_carb(double flowRateScfm);
        static double flowRate(
            double k_flow,
            double P0,
            double P1,
            double T0,
            double T1,
            double hcr,
            double chokedFlowLimit,
            double chokedFlowRateCached);
        double loseN(double dn, double E_k_per_mol);

        // Realistic cylinder model (Xan & Claude, engine cylinder_model >= 1): gas moved between
        // volumes carries enthalpy (internal energy + flow work) instead of internal energy only.
        // The source loses exactly what an adiabatic emptying by that fraction removes,
        // E (1 - (1 - x)^gamma), so its energy stays positive for any step.
        static void setEnthalpyFlow(bool on) { s_enthalpyFlow = on; }
        static bool enthalpyFlow() { return s_enthalpyFlow; }
        double outflowEnergyPerMol(double dn) const;

        // Realistic thermodynamics (C2, cylinder_model >= 1): c_v/R = A + B T, A and B blended
        // between fresh charge and burned gas by the burned fraction x_b = 1 - p_o2 / 0.21 - p_fuel
        // (air is 21% O2 in this model), e(T) = R (A T + B T^2 / 2) (zero at 0 K as in ATG), p = n R T / V,
        // gamma = 1 + 1/(A + B T). The burned-gas curve is an effective one (some dissociation).
        static constexpr double ThermoA_fresh = 2.38, ThermoB_fresh = 4.1e-4;
        static constexpr double ThermoA_burned = 2.75, ThermoB_burned = 7.0e-4;
        static void setRealThermo(bool on) { s_realThermo = on; }
        static bool realThermo() { return s_realThermo; }
        inline static double burnedFraction(const Mix &mix);
        inline static double thermoA(const Mix &mix);
        inline static double thermoB(const Mix &mix);
        // Internal energy per mol at T, and T from it (either model; mix for the realistic one).
        inline double energyPerMolAt(double T) const;
        inline double energyPerMolAt(double T, const Mix &mix) const;
        inline static double realEnergyPerMol(double T, const Mix &mix);
        inline static double realTemperature(double e, const Mix &mix);
        // h / e of this gas (= gamma for constant c_v).
        inline double enthalpyRatio() const;
        // Per-mol enthalpy of this gas.
        inline double enthalpyPerMol() const;
        double gainN(double dn, double E_k_per_mol, const Mix &mix = {});
        void dissipateExcessVelocity();

        void updateVelocity(double dt, double beta = 1.0);
        void dissipateVelocity(double dt, double timeConstant);

        static double flow(const FlowParameters &params);
        double flow(double k_flow, double dt, double P_env, double T_env, const Mix &mix = {});

        double pressureEquilibriumMaxFlow(const GasSystem *b) const;
        double pressureEquilibriumMaxFlow(double P_env, double T_env) const;

        inline static constexpr double kineticEnergyPerMol(double T, int degreesOfFreedom);
        inline static constexpr double heatCapacityRatio(int degreesOfFreedom);
        inline static double chokedFlowLimit(int degreesOfFreedom);
        inline static double chokedFlowRate(int degreesOfFreedom);

        inline double approximateDensity() const;
        inline int degreesOfFreedom() const { return m_degreesOfFreedom; }
        inline double n() const;
        inline double n(double V) const;
        inline double kineticEnergy() const;
        inline double kineticEnergy(double n) const;
        inline double kineticEnergyPerMol() const { return kineticEnergy(1.0); }
        inline double totalEnergy() const;
        inline double bulkKineticEnergy() const;
        inline double c() const;
        inline double dynamicPressure(double dx, double dy) const;
        inline double mass() const;
        inline double pressure() const;
        inline double temperature() const;
        inline double velocity_x() const;
        inline double velocity_y() const;
        inline double volume() const;
        inline double volume(double n) const;
        inline double n_fuel() const;
        inline double n_inert() const;
        inline double n_o2() const;
        inline double heatCapacityRatio() const;
        inline Mix mix() const { return m_state.mix; }

    protected:
        State m_state;

        int m_degreesOfFreedom = 5;
        static bool s_enthalpyFlow;
        static bool s_realThermo;

        // Realistic thermo: cached temperature for (E_k / n, mix) (sqrt + blend per evaluation).
        mutable double m_cacheE = -1, m_cacheO2 = -1, m_cacheFuel = -1, m_cacheT = 0;

        double m_chokedFlowLimit = 0;
        double m_chokedFlowFactorCached = 0;

        double m_width = 0.0;
        double m_height = 0.0;
        double m_dx = 0.0;
        double m_dy = 0.0;
};

inline constexpr double GasSystem::kineticEnergyPerMol(double T, int degreesOfFreedom) {
    return 0.5 * T * constants::R * degreesOfFreedom;
}

inline constexpr double GasSystem::heatCapacityRatio(int degreesOfFreedom) {
    return 1.0 + (2.0 / degreesOfFreedom);
}

inline double GasSystem::chokedFlowLimit(int degreesOfFreedom) {
    const double hcr = heatCapacityRatio(degreesOfFreedom);
    return std::pow((2.0 / (hcr + 1)), hcr / (hcr - 1));
}

inline double GasSystem::chokedFlowRate(int degreesOfFreedom) {
    const double hcr = heatCapacityRatio(degreesOfFreedom);
    double flowRate =
        std::sqrt(hcr) * std::pow(2 / (hcr + 1), (hcr + 1) / (2 * (hcr - 1)));

    return flowRate;
}

inline double GasSystem::approximateDensity() const {
    return (units::AirMolecularMass * n()) / volume();
}

inline double GasSystem::n() const {
    return m_state.n_mol;
}

inline double GasSystem::n(double V) const {
    return (V / volume()) * n();
}

inline double GasSystem::kineticEnergy() const {
    return m_state.E_k;
}

inline double GasSystem::kineticEnergy(double n) const {
    return (kineticEnergy() / this->n()) * n;
}

inline double GasSystem::c() const {
    if (n() == 0 || kineticEnergy() == 0) return 0;

    const double hcr = heatCapacityRatio();
    const double staticPressure = pressure();
    const double density = approximateDensity();
    const double c = std::sqrt(staticPressure * hcr / density);

    return c;
}

inline double GasSystem::totalEnergy() const {
    if (n() == 0) return 0;

    const double invMass = 1 / mass();
    const double v_x = m_state.momentum[0] * invMass;
    const double v_y = m_state.momentum[1] * invMass;
    const double v_squared = v_x * v_x + v_y * v_y;

    return kineticEnergy() + 0.5 * mass() * v_squared;
}

inline double GasSystem::bulkKineticEnergy() const {
    const double m = mass();
    if (m == 0) return 0;

    const double v_x = m_state.momentum[0] / m;
    const double v_y = m_state.momentum[1] / m;
    const double v_squared = v_x * v_x + v_y * v_y;
    return 0.5 * m * v_squared;
}

inline double GasSystem::dynamicPressure(double dx, double dy) const {
    if (n() == 0 || kineticEnergy() == 0) return 0;

    const double inverseMass = 1 / this->mass();
    const double v = inverseMass * (dx * m_state.momentum[0] + dy * m_state.momentum[1]);

    if (v <= 0) {
        return 0;
    }

    const double hcr = heatCapacityRatio();
    const double staticPressure = pressure();
    const double density = approximateDensity();
    const double c_squared = staticPressure * hcr / density;
    const double machNumber_squared = v * v / c_squared;

    // Below is equivalent to:
    // staticPressure * pow(1 + ((hcr - 1) / 2) * machNumber * machNumber, hcr / (hcr - 1)) - 1)

    const double x = 1 + ((hcr - 1) / 2) * machNumber_squared;
    if (s_realThermo) {
        // (1 + y)^k - 1, k = gamma / (gamma - 1); series for small y.
        const double y = x - 1, k = hcr / (hcr - 1);
        const double r = (y < 0.1)
            ? y * k * (1 + y * (k - 1) / 2 * (1 + y * (k - 2) / 3 * (1 + y * (k - 3) / 4)))
            : std::pow(x, k) - 1;
        return staticPressure * r;
    }
    double x_d;
    switch (m_degreesOfFreedom) {
    case 3:
        x_d = x * x * x * x * x;
        break;
    case 5:
    {
        const double x_2 = x * x;
        const double x_3 = x_2 * x;
        x_d = x_3 * x_3 * x;
        break;
    }
    default:
        x_d = x;
    }

    return staticPressure * (std::sqrt(x_d) - 1);
}

inline double GasSystem::mass() const {
    return units::AirMolecularMass * n();
}

inline double GasSystem::burnedFraction(const Mix &mix) {
    const double xb = 1 - mix.p_o2 * (1.0 / 0.21) - mix.p_fuel;
    return (xb < 0) ? 0 : (xb > 1 ? 1 : xb);
}

inline double GasSystem::thermoA(const Mix &mix) {
    return ThermoA_fresh + (ThermoA_burned - ThermoA_fresh) * burnedFraction(mix);
}

inline double GasSystem::thermoB(const Mix &mix) {
    return ThermoB_fresh + (ThermoB_burned - ThermoB_fresh) * burnedFraction(mix);
}

inline double GasSystem::realEnergyPerMol(double T, const Mix &mix) {
    return constants::R * T * (thermoA(mix) + 0.5 * thermoB(mix) * T);
}

inline double GasSystem::realTemperature(double e, const Mix &mix) {
    // R (A T + B T^2 / 2) = e  ->  T = (sqrt(A^2 + 2 B e / R) - A) / B, written stably.
    const double A = thermoA(mix), B = thermoB(mix);
    const double q = 2 * B * e / constants::R;
    if (q <= 0) return 0;
    return q / (B * (std::sqrt(A * A + q) + A));
}

inline double GasSystem::energyPerMolAt(double T) const {
    return energyPerMolAt(T, m_state.mix);
}

inline double GasSystem::energyPerMolAt(double T, const Mix &mix) const {
    return s_realThermo ? realEnergyPerMol(T, mix) : 0.5 * T * constants::R * m_degreesOfFreedom;
}

inline double GasSystem::pressure() const {
    const double volume = this->volume();
    if (s_realThermo) {
        return (volume != 0) ? n() * constants::R * temperature() / volume : 0;
    }
    return (volume != 0)
        ? kineticEnergy() / (0.5 * m_degreesOfFreedom * volume)
        : 0;
}

inline double GasSystem::temperature() const {
    if (n() == 0) return 0;
    else if (s_realThermo) {
        const double e = kineticEnergy() / n();
        if (e != m_cacheE || m_state.mix.p_o2 != m_cacheO2 || m_state.mix.p_fuel != m_cacheFuel) {
            m_cacheE = e; m_cacheO2 = m_state.mix.p_o2; m_cacheFuel = m_state.mix.p_fuel;
            m_cacheT = realTemperature(e, m_state.mix);
        }
        return m_cacheT;
    }
    else return kineticEnergy() / (0.5 * m_degreesOfFreedom * n() * constants::R);
}

inline double GasSystem::enthalpyRatio() const {
    if (!s_realThermo) return heatCapacityRatio(m_degreesOfFreedom);
    if (n() <= 0 || kineticEnergy() <= 0) return 1.0 + 1.0 / thermoA(m_state.mix);
    return 1.0 + constants::R * temperature() * n() / kineticEnergy();
}

inline double GasSystem::enthalpyPerMol() const {
    return (n() > 0) ? kineticEnergyPerMol() * enthalpyRatio() : 0.0;
}

inline double GasSystem::velocity_x() const {
    if (n() == 0) return 0;
    else return m_state.momentum[0] / mass();
}

inline double GasSystem::velocity_y() const {
    if (n() == 0) return 0;
    else return m_state.momentum[1] / mass();
}

inline double GasSystem::volume() const {
    return m_state.V;
}

inline double GasSystem::volume(double n) const {
    return n * this->n() / volume();
}

inline double GasSystem::n_fuel() const {
    return m_state.mix.p_fuel * n();
}

inline double GasSystem::n_inert() const {
    return m_state.mix.p_inert * n();
}

inline double GasSystem::n_o2() const {
    return m_state.mix.p_o2 * n();
}

inline double GasSystem::heatCapacityRatio() const {
    if (s_realThermo) return 1.0 + 1.0 / (thermoA(m_state.mix) + thermoB(m_state.mix) * temperature());
    return heatCapacityRatio(m_degreesOfFreedom);
}

#endif /* ATG_ENGINE_SIM_GAS_SYSTEM_H */

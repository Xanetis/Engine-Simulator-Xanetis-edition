#ifndef ATG_ENGINE_SIM_INTAKE_H
#define ATG_ENGINE_SIM_INTAKE_H

#include "part.h"

#include "gas_system.h"

class ForcedInduction;

class Intake : public Part {
    public:
        struct Parameters {
            // Plenum volume
            double volume;

            // Plenum dimensions
            double CrossSectionArea;

            // Input flow constant
            double InputFlowK;

            // Idle-circuit flow constant
            double IdleFlowK;

            // Flow rate from plenum to runner
            double RunnerFlowRate;

            // Molecular air fuel ratio (defaults to ideal for octane)
            double MolecularAfr = (25.0 / 2.0);

            // Throttle plate position at idle
            double IdleThrottlePlatePosition = 0.975;

            // Runner volume
            double RunnerLength = units::distance(4.0, units::inch);

            // Velocity decay factor
            double VelocityDecay = 0.5;
        };

    public:
        Intake();
        virtual ~Intake();

        void initialize(Parameters &params);
        virtual void destroy();

        void process(double dt);

        inline double getRunnerFlowRate() const { return m_runnerFlowRate; }
        inline double getThrottlePlatePosition() const { return m_idleThrottlePlatePosition * m_throttle; }
        inline double getRunnerLength() const { return m_runnerLength; }
        inline double getPlenumCrossSectionArea() const { return m_crossSectionArea; }
        inline double getVelocityDecay() const { return m_velocityDecay; }

        // Absolute pressure of the air upstream of the throttle (1 atm = no boost).
        inline double getInletPressure() const { return m_inletPressure; }
        inline void setInletPressure(double pressure) { m_inletPressure = pressure; }

        // Temperature of the air upstream of the throttle [K].
        inline double getChargeTemperature() const { return m_chargeTemperature; }
        inline void setChargeTemperature(double temperature) { m_chargeTemperature = temperature; }

        // Turbo/supercharger feeding this intake (not owned; nullptr = none).
        inline ForcedInduction *getForcedInduction() const { return m_forcedInduction; }
        inline void setForcedInduction(ForcedInduction *fi) { m_forcedInduction = fi; }

        GasSystem m_system;
        double m_throttle;

        double m_flow;
        double m_flowRate;
        double m_totalFuelInjected;

    protected:
        double m_crossSectionArea;
        double m_inputFlowK;
        double m_idleFlowK;
        double m_runnerFlowRate;
        double m_molecularAfr;
        double m_idleThrottlePlatePosition;
        double m_runnerLength;
        double m_velocityDecay;

        GasSystem m_atmosphere;
        double m_inletPressure = units::pressure(1.0, units::atm);
        double m_chargeTemperature = units::celcius(25.0);
        ForcedInduction *m_forcedInduction = nullptr;
};

#endif /* ATG_ENGINE_SIM_INTAKE_H */

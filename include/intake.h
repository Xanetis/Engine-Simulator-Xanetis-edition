#ifndef ATG_ENGINE_SIM_INTAKE_H
#define ATG_ENGINE_SIM_INTAKE_H

#include "part.h"

#include "gas_system.h"

#include <vector>

class ForcedInduction;
class PipeSolver;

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

            // Runners as 1D pipes (Xan & Claude, realistic cylinder model only): 1 = on.
            double PhysicsRunners = 0.0;
            // Runner pipe diameter [m] (0 = from the head's intake runner cross-section).
            double RunnerDiameter = 0.0;
        };

    public:
        Intake();
        virtual ~Intake();

        void initialize(Parameters &params);
        virtual void destroy();

        void process(double dt);

        // The carburetted mixture this intake delivers at full flow (fuel + air).
        GasSystem::Mix carburettedMix() const;

        inline double getRunnerFlowRate() const { return m_runnerFlowRate; }
        inline double getThrottlePlatePosition() const { return m_idleThrottlePlatePosition * m_throttle; }
        inline double getRunnerLength() const { return m_runnerLength; }
        inline double getPlenumCrossSectionArea() const { return m_crossSectionArea; }
        inline double getVelocityDecay() const { return m_velocityDecay; }

        // Runner pipes (Xan & Claude): one per cylinder (indexed by chamber), from the plenum
        // (open end in the plenum) to the head port (pipe head, coupled to the port volume).
        inline bool wantsRunnerPipes() const { return m_physicsRunners; }
        inline bool hasRunnerPipes() const { return m_runnerPipeCount > 0; }
        inline double getRunnerDiameter() const { return m_runnerDiameter; }
        void buildRunnerPipe(int chamber, double length, double area);
        PipeSolver *getRunnerPipe(int chamber) const;
        // Gas pushed back from the port into the runner (mol, its mix) returns first; last
        // solved inflow for the implicit port coupling [kg/s].
        double &runnerSlugN(int chamber) { return m_slugN[chamber]; }
        GasSystem::Mix &runnerSlugMix(int chamber) { return m_slugMix[chamber]; }
        double &runnerLastInflow(int chamber) { return m_lastInflow[chamber]; }
        // Between the coupling phase and the pipe-step phase (Xan & Claude, threads): what the
        // port pushed into the pipe this step and its temperature, and what the pipe's open end
        // exchanged with the plenum (applied at the next coupling: the plenum changes on the main
        // thread meanwhile).
        struct RunnerPhase { double mIn = 0, portT = 0, dm = 0, dE = 0, pipeN = 0; bool pending = false; };
        RunnerPhase &runnerPhase(int chamber) { return m_phase[chamber]; }
        double m_ambientP = 0, m_ambientT = 0;   // plenum state for this step's pipe steps
        GasSystem::Mix m_plenumMix;              // and its mix (for the couplings)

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

        bool m_physicsRunners = false;
        double m_runnerDiameter = 0.0;
        int m_runnerPipeCount = 0;
        std::vector<PipeSolver *> m_runnerPipes;
        std::vector<double> m_slugN, m_lastInflow;
        std::vector<GasSystem::Mix> m_slugMix;
        std::vector<RunnerPhase> m_phase;
};

#endif /* ATG_ENGINE_SIM_INTAKE_H */

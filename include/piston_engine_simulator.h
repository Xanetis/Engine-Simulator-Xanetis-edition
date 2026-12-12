#ifndef ATG_ENGINE_SIM_PISTON_ENGINE_SIMULATOR_H
#define ATG_ENGINE_SIM_PISTON_ENGINE_SIMULATOR_H

#include "simulator.h"

#include "engine.h"
#include "transmission.h"
#include "combustion_chamber.h"
#include "vehicle.h"
#include "synthesizer.h"
#include "dynamometer.h"
#include "starter_motor.h"
#include "derivative_filter.h"
#include "vehicle_drag_constraint.h"
#include "delay_filter.h"
#include "afterfire.h"

#include "scs.h"

#include <chrono>

class PistonEngineSimulator : public Simulator {
    public:
        // Section timers for the real-time study (Xan & Claude, harness: ESPROF=1) [s]:
        // 0 ignition + chamber update, 1 ATG exhaust/intake volumes, 2 chamber flows,
        // 3 intake runner pipes, 4 exhaust pipes, 5 writeToSynthesizer; inside 3/4: 6 exhaust
        // coupling, 7 intake coupling solve.
        static bool s_profOn;
        static double s_prof[10];
        static long long s_profSolves, s_profEvals;   // implicit coupling solves / flow evaluations
        PistonEngineSimulator();
        virtual ~PistonEngineSimulator() override;

        void loadSimulation(Engine *engine, Vehicle *vehicle, Transmission *transmission);

        virtual double getTotalExhaustFlow() const;
        void endFrame();

        // Tailpipe sound of the last frame (summed over the exhausts with a gas-dynamics pipe):
        // pressure at 1 m [Pa] and volume flux [m^3/s], one sample per fluid step.
        const std::vector<float> &getFramePipePressure() const { return m_framePipeP; }
        const std::vector<float> &getFramePipeFlux() const { return m_framePipeQ; }
        virtual void destroy() override;

        void setFluidSimulationSteps(int steps) { m_fluidSimulationSteps = steps; }
        int getFluidSimulationSteps() const { return m_fluidSimulationSteps; }
        int getFluidSimulationFrequency() const { return m_fluidSimulationSteps * getSimulationFrequency(); }

        virtual double getAverageOutputSignal() const override;

        DerivativeFilter m_derivativeFilter;

    protected:
        virtual void simulateStep_() override;

    protected:
        void placeAndInitialize();
        void placeCylinder(int i);
        
    protected:
        virtual void writeToSynthesizer() override;
        void writeToSynthesizer_();

        // pipe_physics 2 (Xan & Claude): flow from every runner of this exhaust into the pipe
        // head, solved together against the pipe-end response p = p0 + (c/A)(mdot - mdot_prev).
        void couplePipeRunners(ExhaustSystem *exhaust, double dt);
        void settleIntakePlenum(Intake *intake);
        void coupleIntakeRunners(Intake *intake, double dt, int j0, int j1);
        void advanceIntakeRunners(Intake *intake, double dt, int j0, int j1);

    public:
        // Pipe work as tasks (Xan & Claude, 2d R5): every exhaust system with a pipe and every
        // intake with runner pipes. Phase 1 (couple) needs this step's valve flows and must end
        // before the next step's valve flows; phase 2 (advance) only touches the task's pipes and
        // runs, on worker threads, while the main thread does the next step's valve flows.
        struct PipeTask { ExhaustSystem *exhaust = nullptr; Intake *intake = nullptr; int j0 = 0, j1 = 0; };
        int pipeTaskCount() const { return (int)m_pipeTasks.size(); }
        bool pipeTaskIsIntake(int task) const { return m_pipeTasks[task].intake != nullptr; }
        void pipeCouple(int task, double dt);
        void pipeAdvance(int task, double dt);
        int pipeThreadCount() const;
        void pipeWorkerReport(double simTime) const;

    protected:
        DelayFilter *m_delayFilters;

        atg_scs::FixedPositionConstraint *m_crankConstraints;
        atg_scs::ClutchConstraint *m_crankshaftLinks;
        atg_scs::RotationFrictionConstraint *m_crankshaftFrictionConstraints;
        atg_scs::LineConstraint *m_cylinderWallConstraints;
        atg_scs::LinkConstraint *m_linkConstraints;
        atg_scs::RigidBody m_vehicleMass;
        VehicleDragConstraint m_vehicleDrag;

        std::chrono::steady_clock::time_point m_simulationStart;
        std::chrono::steady_clock::time_point m_simulationEnd;

        Engine *m_engine;
        Transmission *m_transmission;
        Vehicle *m_vehicle;

        double *m_exhaustFlowStagingBuffer;

        Afterfire m_afterfire;
        bool m_afterfireEnabled = false;

        int m_fluidSimulationSteps;
        int m_cylinderSubsteps = 1;   // valve flows every k-th fluid step (experiment, ESCYLSUB)
        int m_pipeCount = 0;   // exhaust systems with pipe gas dynamics (Xan & Claude)
        double m_pipeLastRpm = 0, m_pipeRpmRate = 0, m_pipeOverrun = 0;
        std::vector<PipeTask> m_pipeTasks;
        class PipeWorkers *m_pipeWorkers = nullptr;
        void startPipeWorkers();
        void stopPipeWorkers();
        void collectPipeAudio();
        std::vector<float> m_framePipeP, m_framePipeQ, m_pipeAudioP, m_pipeAudioQ;
};

#endif /* ATG_ENGINE_SIM_PISTON_ENGINE_SIMULATOR_H */

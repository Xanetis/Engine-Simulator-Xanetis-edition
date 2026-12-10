#ifndef ATG_ENGINE_SIM_EXHAUST_SYSTEM_H
#define ATG_ENGINE_SIM_EXHAUST_SYSTEM_H

#include "part.h"

#include "gas_system.h"
#include "impulse_response.h"

#include <vector>

class ForcedInduction;
class PipeSolver;

class ExhaustSystem : public Part {
    friend class Engine;

    public:
        struct Parameters {
            double length;
            double collectorCrossSectionArea;
            double outletFlowRate;
            double primaryTubeLength;
            double primaryFlowRate;
            double velocityDecay;
            double audioVolume;
            ImpulseResponse *impulseResponse;
            double rasp = 0.0;  // shock-steepening amount 0..1 (Xan & Claude)
            double afterfire = 0.0;  // overrun pops/crackles 0..1 (Xan & Claude)
            double dryMix = 0.0;     // raw signal share next to the IR 0..1 (Xan & Claude)

            // Pipe gas dynamics (Xan & Claude): 0 = off (ATG model only), 1 = sound from a 1D
            // gas-dynamics pipe fed with the exhaust valve flow (engine unchanged), 2 = the pipe
            // replaces the collector volume and the outlet: the runners flow into the pipe's
            // head section and feel its pressure (waves act back on the engine).
            double pipePhysics = 0.0;
            double pipeDx = 0.015;              // [m] cell size
            double pipeRoughness = 0.045e-3;    // [m] wall roughness (steel)
            double pipeWallTemperature = 450.0; // [K]
            double pipeCoolKnee = 600.0;        // [K] valve gas above this is cooled (port heat loss)
            double pipeCoolEta = 0.31;          //     T -> knee + (T - knee) * eta
            double pipeSourceLowpass = 8000.0;  // [Hz] valve flow low-pass (engine step chatter)
            double pipeCollectorLength = 0.15;  // [m] head section the runners flow into (pipe_physics 2)
        };

    public:
        ExhaustSystem();
        virtual ~ExhaustSystem();

        void initialize(const Parameters &params);
        virtual void destroy();

        void process(double dt);

        inline int getIndex() const { return m_index; }
        inline double getLength() const { return m_length; }
        inline double getFlow() const { return m_flow; }
        inline double getAudioVolume() const { return m_audioVolume; }
        inline double getPrimaryFlowRate() const { return m_primaryFlowRate; }
        inline double getCollectorCrossSectionArea() const { return m_collectorCrossSectionArea; }
        inline double getPrimaryTubeLength() const { return m_primaryTubeLength; }
        inline double getVelocityDecay() const { return m_velocityDecay; }
        inline ImpulseResponse *getImpulseResponse() const { return m_impulseResponse; }
        inline double getRasp() const { return m_rasp; }
        inline double getAfterfire() const { return m_afterfire; }
        inline double getDryMix() const { return m_dryMix; }

        inline GasSystem *getSystem() { return &m_system; }

        // Pipe gas dynamics (Xan & Claude). Per fluid step: pipeInject() for every
        // cylinder on this exhaust, then pipeStep(). The pipe sound (pressure at 1 m from
        // the outlet, free field, and the outlet volume flux) is collected at the fluid
        // rate until takePipeAudio().
        inline bool hasPipe() const { return m_pipe != nullptr; }
        inline PipeSolver *getPipe() const { return m_pipe; }
        void pipeInject(double dm, double temperature);
        void pipeStep(double dt);
        void takePipeAudio(std::vector<float> &pressure, std::vector<float> &volumeFlux);
        inline bool pipeFeedback() const { return m_pipe != nullptr && m_pipeFeedback; }
        // pipe_physics 2: after the cylinders flowed into the collector (mirroring the pipe
        // head), hand the net gas over to the pipe.
        void pipeCollectFeedback();

        // Absolute pressure the exhaust flows out against (1 atm, more with a turbine).
        inline double getOutletPressure() const { return m_outletPressure; }
        inline void setOutletPressure(double pressure) { m_outletPressure = pressure; }

        // Turbocharger whose turbine this exhaust drives (not owned; nullptr = none).
        inline ForcedInduction *getForcedInduction() const { return m_forcedInduction; }
        inline void setForcedInduction(ForcedInduction *fi) { m_forcedInduction = fi; }

    protected:
        GasSystem m_atmosphere;
        GasSystem m_system;

        ImpulseResponse *m_impulseResponse;

        double m_length;
        double m_primaryTubeLength;
        double m_collectorCrossSectionArea;
        double m_primaryFlowRate;
        double m_outletFlowRate;
        double m_audioVolume;
        double m_velocityDecay;
        int m_index;

        double m_flow;
        double m_outletPressure = units::pressure(1.0, units::atm);
        double m_rasp = 0.0;
        double m_afterfire = 0.0;
        double m_dryMix = 0.0;
        ForcedInduction *m_forcedInduction = nullptr;

        PipeSolver *m_pipe = nullptr;
        double m_pipeCoolKnee = 600.0, m_pipeCoolEta = 0.31, m_pipeSourceLowpass = 8000.0;
        double m_pipeDm = 0, m_pipeDmT = 0, m_pipeDmPos = 0, m_pipeLastT = 293.15;
        double m_pipeLastQ = 0;
        bool m_pipeFeedback = false;
        int m_pipeHeadCells = 10;
        double m_collN0 = 0, m_collE0 = 0, m_collT0 = 293.15;
        double m_pipeLp[7] = { 0 };      // source low-pass biquad: b0 b1 b2 a1 a2, state x1..
        double m_pipeLpState[4] = { 0 };
        double m_pipeLpRate = 0;
        std::vector<float> m_pipeAudioP, m_pipeAudioQ;
};

#endif /* ATG_ENGINE_SIM_EXHAUST_SYSTEM_H */

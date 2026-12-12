#ifndef ATG_ENGINE_SIM_EXHAUST_SYSTEM_H
#define ATG_ENGINE_SIM_EXHAUST_SYSTEM_H

#include "part.h"

#include "gas_system.h"
#include "impulse_response.h"

#include <cstdint>
#include <vector>

class ForcedInduction;
class PipeSolver;
class PipeNetwork;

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
            // replaces the collector volume and the outlet: the runners flow straight into the
            // pipe head and feel its pressure (waves act back on the engine).
            double pipePhysics = 0.0;
            double pipeDx = 0.015;              // [m] cell size
            double pipeRoughness = 0.045e-3;    // [m] wall roughness (steel)
            double pipeWallTemperature = 450.0; // [K]
            double pipeCoolKnee = 600.0;        // [K] valve gas above this is cooled (port heat loss)
            double pipeCoolEta = 0.31;          //     T -> knee + (T - knee) * eta
            double pipeSourceLowpass = 8000.0;  // [Hz] valve flow low-pass (engine step chatter)
            double pipeTurbineVolume = 1.5e-3;  // [m^3] turbine housing + manifold (pipe_physics 2 with a turbo)
            double pipeMuffler = 0.0;           // 0..1: rear chamber (area ratio 1 + 8 m, packing, baffles)
            double pipeCat = 0.0;               // 0..1: catalytic converter (monolith resistance)
            double pipeResonator = 0.0;         // 0..1: mid-pipe chamber
            double pipeTurbulence = 0.45;       // valve-jet turbulence on overrun: broadband flow fluctuation, x |mdot|
            double pipeCollectorVolume = 0.0;   // [m^3] NA only: merge volume between the runners and the pipe (0 = none)
            // Pipe network layout (NA engines): 0 = all cylinders into one pipe head (original),
            // 1 = N-1 (a primary pipe per cylinder, joined into the main pipe), 2 = N-N (a primary
            // and a main pipe with its own muffler and outlet per cylinder), with an optional
            // balance pipe between neighbouring pipes.
            double pipeLayout = 0.0;
            double pipeBalanceAt = 0.0;         // [m] from the head along the main pipes (0 = none)
            double pipeBalanceDiameter = 0.0;   // [m] (0 = 0.6 x main pipe diameter)
            double pipeBalanceLength = 0.15;    // [m]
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
        inline bool hasPipe() const { return m_pipe != nullptr || m_net != nullptr; }
        inline bool hasNetwork() const { return m_net != nullptr; }
        inline PipeNetwork *getNetwork() const { return m_net; }
        inline int getPipeLayout() const { return m_pipeLayout; }

        // Builds the pipe network (layout 1/2) once the cylinders are known: one primary pipe per
        // cylinder (chamber index, primary length, primary cross-section area).
        struct CylinderLink { int chamber; double primaryLength; double primaryArea; };
        void buildPipeNetwork(const std::vector<CylinderLink> &cylinders);
        int pipeInletFor(int chamber) const;
        void pipeInjectTo(int pipeIndex, double dm, double temperature);
        double getPipeLastInflowOf(int pipeIndex) const { return m_netLastInflow[pipeIndex]; }
        void setPipeLastInflowOf(int pipeIndex, double mdot) { m_netLastInflow[pipeIndex] = mdot; }
        inline PipeSolver *getPipe() const { return m_pipe; }
        void pipeInject(double dm, double temperature);
        void pipeStep(double dt);
        void takePipeAudio(std::vector<float> &pressure, std::vector<float> &volumeFlux);
        inline bool pipeFeedback() const { return (m_pipe != nullptr || m_net != nullptr) && m_pipeFeedback; }
        // 0..1, how much of pipe_turbulence applies now (set by the simulator: overrun only).
        inline void setPipeTurbulenceScale(double s) { m_turbScale = s; }
        // Taken over by the pipe step in the coupling phase (the main thread may set the next
        // value while a worker thread still runs the previous pipe step).
        inline void latchPipeTurbulenceScale() { m_turbScaleStep = m_turbScale; }
        // pipe_physics 2 with a turbocharger: the runners fill the turbine housing (the collector
        // volume, resized), which empties into the pipe through the turbine.
        inline bool pipeTurbine() const { return pipeFeedback() && m_forcedInduction != nullptr; }
        // A housing between the runners and the pipe: the turbine housing, or (NA) a merge collector.
        inline bool pipeHousing() const { return pipeTurbine() || (pipeFeedback() && m_pipeCollectorVolume > 0); }
        inline double getOutletFlowRate() const { return m_outletFlowRate; }
        // Turbine flow capacity (pipe_physics 2 + turbo): a fixed turbine nozzle plus a wastegate
        // that opens when the boost reaches its target.
        inline double getTurbineFlowRate() const { return m_turbineK > 0 ? m_turbineK : 0.2 * m_outletFlowRate; }
        void updateTurbine(double pressureDrop, double dt);
        // pipe_physics 2: net mass flow put into the pipe head in the last fluid step [kg/s]
        // (the linearisation point of the runner-to-pipe coupling).
        inline double getPipeLastInflow() const { return m_pipeLastInflow; }
        inline void setPipeLastInflow(double mdot) { m_pipeLastInflow = mdot; }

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
        PipeNetwork *m_net = nullptr;
        int m_pipeLayout = 0;
        double m_balanceAt = 0, m_balanceDiameter = 0, m_balanceLength = 0.15;
        std::vector<int> m_netInletOfChamber;
        std::vector<double> m_netDm, m_netDmT, m_netDmPos, m_netLastT, m_netLastInflow, m_netMdot, m_netH;
        struct TurbState { double hpX = 0, hpY = 0, lpY = 0; };
        std::vector<TurbState> m_netTurb;
        double turbulenceSample(TurbState &st, double dt);
        void pipeStepNetwork(double dt);
        double m_pipeCoolKnee = 600.0, m_pipeCoolEta = 0.31, m_pipeSourceLowpass = 8000.0;
        double m_pipeDm = 0, m_pipeDmT = 0, m_pipeDmPos = 0, m_pipeLastT = 293.15;
        double m_pipeLastQ = 0;
        bool m_pipeFeedback = false;
        double m_pipeLastInflow = 0;
        double m_pipeTurbineVolume = 1.5e-3;
        double m_pipeCollectorVolume = 0.0;
        bool m_housingReady = false;
        double m_pipeTurbulence = 0.45;
        double m_turbScale = 0.0;
        double m_turbScaleStep = 0.0;
        uint64_t m_turbRng = 0x9E3779B97F4A7C15ull;
        double m_turbHpX = 0, m_turbHpY = 0, m_turbLpY = 0;
        double m_turbineK = 0, m_turbineDp = 0;
        double m_pipeLp[7] = { 0 };      // source low-pass biquad: b0 b1 b2 a1 a2, state x1..
        double m_pipeLpState[4] = { 0 };
        double m_pipeLpRate = 0;
        std::vector<float> m_pipeAudioP, m_pipeAudioQ;
};

#endif /* ATG_ENGINE_SIM_EXHAUST_SYSTEM_H */

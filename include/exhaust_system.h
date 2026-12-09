#ifndef ATG_ENGINE_SIM_EXHAUST_SYSTEM_H
#define ATG_ENGINE_SIM_EXHAUST_SYSTEM_H

#include "part.h"

#include "gas_system.h"
#include "impulse_response.h"

class ForcedInduction;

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
};

#endif /* ATG_ENGINE_SIM_EXHAUST_SYSTEM_H */

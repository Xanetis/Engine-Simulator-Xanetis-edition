#ifndef ATG_ENGINE_SIM_FORCED_INDUCTION_NODE_H
#define ATG_ENGINE_SIM_FORCED_INDUCTION_NODE_H

// Script node for turbochargers / superchargers (Xan & Claude).

#include "object_reference_node.h"

#include "engine_context.h"
#include "function_node.h"

#include "engine_sim.h"

namespace es_script {

    class ForcedInductionNode : public ObjectReferenceNode<ForcedInductionNode> {
    public:
        ForcedInductionNode() { /* void */ }
        virtual ~ForcedInductionNode() { /* void */ }

        // One unit per script node, however many intakes/exhausts reference it.
        ForcedInduction *generate(EngineContext *context) {
            ForcedInduction *existing = context->getForcedInduction(this);
            if (existing != nullptr) return existing;

            ForcedInduction::Parameters parameters = m_parameters;
            parameters.type = m_supercharger
                ? ForcedInduction::Type::Supercharger
                : ForcedInduction::Type::Turbocharger;
            parameters.boostCurve = (m_boostCurve != nullptr)
                ? m_boostCurve->generate(context)
                : nullptr;

            // Script floats arrive as double; the sound layer uses float.
            parameters.sound.whistleFrequency = (float)m_whistleFrequency;
            parameters.sound.whistleVolume = (float)m_whistleVolume;
            parameters.sound.whooshVolume = (float)m_whooshVolume;
            parameters.sound.bovVolume = (float)m_bovVolume;
            parameters.sound.flutterVolume = (float)m_flutterVolume;
            parameters.sound.twin = m_twin;

            ForcedInduction *fi = new ForcedInduction;
            fi->initialize(parameters);

            context->addForcedInduction(this, fi);
            context->getEngine()->addForcedInduction(fi);

            return fi;
        }

    protected:
        virtual void registerInputs() {
            addInput("supercharger", &m_supercharger);
            addInput("boost_curve", &m_boostCurve);
            addInput("spool_up_time", &m_parameters.spoolUpTime);
            addInput("spool_down_time", &m_parameters.spoolDownTime);
            addInput("bov_vent_time", &m_parameters.bovVentTime);
            addInput("pressure_response_time", &m_parameters.pressureResponseTime);
            addInput("compressor_efficiency", &m_parameters.compressorEfficiency);
            addInput("intercooler_efficiency", &m_parameters.intercoolerEfficiency);
            addInput("ambient_temperature", &m_parameters.ambientTemperature);
            addInput("backpressure_ratio", &m_parameters.backpressureRatio);
            addInput("whistle_frequency", &m_whistleFrequency);
            addInput("whistle_volume", &m_whistleVolume);
            addInput("whoosh_volume", &m_whooshVolume);
            addInput("bov_volume", &m_bovVolume);
            addInput("flutter_volume", &m_flutterVolume);
            addInput("twin", &m_twin);

            ObjectReferenceNode<ForcedInductionNode>::registerInputs();
        }

        virtual void _evaluate() {
            setOutput(this);

            // Read inputs
            readAllInputs();
        }

        bool m_supercharger = false;
        FunctionNode *m_boostCurve = nullptr;
        double m_whistleFrequency = 2950.0;
        double m_whistleVolume = 1.0;
        double m_whooshVolume = 1.0;
        double m_bovVolume = 1.0;
        double m_flutterVolume = 1.0;
        bool m_twin = false;
        ForcedInduction::Parameters m_parameters;
    };

    // Default for intake/exhaust_system: no forced induction (null reference).
    class NoForcedInductionNode : public ObjectReferenceNode<ForcedInductionNode> {
    public:
        NoForcedInductionNode() { /* void */ }
        virtual ~NoForcedInductionNode() { /* void */ }

    protected:
        virtual void _evaluate() {
            setOutput(nullptr);
        }
    };

} /* namespace es_script */

#endif /* ATG_ENGINE_SIM_FORCED_INDUCTION_NODE_H */

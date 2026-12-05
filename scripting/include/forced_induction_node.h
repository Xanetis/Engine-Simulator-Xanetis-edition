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

            ObjectReferenceNode<ForcedInductionNode>::registerInputs();
        }

        virtual void _evaluate() {
            setOutput(this);

            // Read inputs
            readAllInputs();
        }

        bool m_supercharger = false;
        FunctionNode *m_boostCurve = nullptr;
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

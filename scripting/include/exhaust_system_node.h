#ifndef ATG_ENGINE_SIM_EXHAUST_SYSTEM_NODE_H
#define ATG_ENGINE_SIM_EXHAUST_SYSTEM_NODE_H

#include "object_reference_node.h"

#include "engine_context.h"
#include "impulse_response_node.h"
#include "forced_induction_node.h"

#include "engine_sim.h"

namespace es_script {

    class ExhaustSystemNode : public ObjectReferenceNode<ExhaustSystemNode> {
    public:
        ExhaustSystemNode() { /* void */ }
        virtual ~ExhaustSystemNode() { /* void */ }

        ExhaustSystem *generate(EngineContext *context) {
            ExhaustSystem *exhaust = context->getExhaust(this);
            ExhaustSystem::Parameters parameters = m_parameters;
            parameters.impulseResponse = m_impulseResponse->generate(context);

            exhaust->initialize(parameters);

            if (m_forcedInduction != nullptr) {
                exhaust->setForcedInduction(m_forcedInduction->generate(context));
            }

            return exhaust;
        }

    protected:
        virtual void registerInputs() {
            addInput("length", &m_parameters.length);
            addInput("collector_cross_section_area", &m_parameters.collectorCrossSectionArea);
            addInput("outlet_flow_rate", &m_parameters.outletFlowRate);
            addInput("primary_tube_length", &m_parameters.primaryTubeLength);
            addInput("primary_flow_rate", &m_parameters.primaryFlowRate);
            addInput("audio_volume", &m_parameters.audioVolume);
            addInput("velocity_decay", &m_parameters.velocityDecay);
            addInput("rasp", &m_parameters.rasp);
            addInput("afterfire", &m_parameters.afterfire);
            addInput("dry_mix", &m_parameters.dryMix);
            addInput("pipe_physics", &m_parameters.pipePhysics);
            addInput("pipe_dx", &m_parameters.pipeDx);
            addInput("pipe_roughness", &m_parameters.pipeRoughness);
            addInput("pipe_wall_temperature", &m_parameters.pipeWallTemperature);
            addInput("pipe_cool_knee", &m_parameters.pipeCoolKnee);
            addInput("pipe_cool_eta", &m_parameters.pipeCoolEta);
            addInput("pipe_source_lowpass", &m_parameters.pipeSourceLowpass);
            addInput("pipe_turbine_volume", &m_parameters.pipeTurbineVolume);
            addInput("pipe_muffler", &m_parameters.pipeMuffler);
            addInput("pipe_cat", &m_parameters.pipeCat);
            addInput("pipe_resonator", &m_parameters.pipeResonator);
            addInput("pipe_turbulence", &m_parameters.pipeTurbulence);
            addInput("pipe_collector_volume", &m_parameters.pipeCollectorVolume);
            addInput("pipe_layout", &m_parameters.pipeLayout);
            addInput("pipe_balance_at", &m_parameters.pipeBalanceAt);
            addInput("pipe_balance_diameter", &m_parameters.pipeBalanceDiameter);
            addInput("pipe_balance_length", &m_parameters.pipeBalanceLength);
            addInput("impulse_response", &m_impulseResponse, InputTarget::Type::Object);
            addInput("forced_induction", &m_forcedInduction, InputTarget::Type::Object);

            ObjectReferenceNode<ExhaustSystemNode>::registerInputs();
        }

        virtual void _evaluate() {
            setOutput(this);

            // Read inputs
            readAllInputs();
        }

        ImpulseResponseNode *m_impulseResponse = nullptr;
        ExhaustSystem::Parameters m_parameters;
        ForcedInductionNode *m_forcedInduction = nullptr;
    };

} /* namespace es_script */

#endif /* ATG_ENGINE_SIM_EXHAUST_SYSTEM_NODE_H */

#ifndef ATG_ENGINE_SIM_PIPE_IMPULSE_RESPONSE_NODE_H
#define ATG_ENGINE_SIM_PIPE_IMPULSE_RESPONSE_NODE_H

// Script node: exhaust impulse response computed from pipe geometry (Xan & Claude).
// Same channel type as impulse_response, so it plugs into exhaust_system().

#include "impulse_response_node.h"

#include "../../include/exhaust_ir_generator.h"

#include <cstdio>
#include <string>

namespace es_script {

    class PipeImpulseResponseNode : public ImpulseResponseNode {
    public:
        PipeImpulseResponseNode() { /* void */ }
        virtual ~PipeImpulseResponseNode() { /* void */ }

        virtual ImpulseResponse *generate(EngineContext *context) override {
            if (m_generated != nullptr) return m_generated;

            ExhaustIrGenerator::Parameters p;
            p.length = m_length;
            p.diameter = m_diameter;
            p.muffler = m_muffler;
            p.cat = m_cat;
            p.resonator = m_resonator;
            p.reverb = m_reverb;
            p.metal = m_metal;
            p.speedOfSound = m_speedOfSound;

            double volume = 0.01;
            const std::vector<int16_t> samples = ExhaustIrGenerator::generate(p, &volume);

            char label[160];
            std::snprintf(label, sizeof(label),
                "pipe(L=%.2fm D=%.1fmm muffler=%.2f cat=%.2f resonator=%.2f)",
                m_length, m_diameter * 1000, m_muffler, m_cat, m_resonator);

            m_generated = new ImpulseResponse;
            m_generated->initializeGenerated(samples, volume * m_pipeVolume, label);
            return m_generated;
        }

    protected:
        virtual void registerInputs() {
            addInput("length", &m_length);
            addInput("diameter", &m_diameter);
            addInput("muffler", &m_muffler);
            addInput("cat", &m_cat);
            addInput("resonator", &m_resonator);
            addInput("reverb", &m_reverb);
            addInput("metal", &m_metal);
            addInput("speed_of_sound", &m_speedOfSound);
            addInput("volume", &m_pipeVolume);

            // Skip ImpulseResponseNode::registerInputs (filename/volume of a file IR).
            ObjectReferenceNode<ImpulseResponseNode>::registerInputs();
        }

        double m_length = 3.0;
        double m_diameter = 0.0635;
        double m_muffler = 0.0;
        double m_cat = 0.0;
        double m_resonator = 0.0;
        double m_reverb = 0.0;
        double m_metal = -1.0;
        double m_speedOfSound = 480.0;
        double m_pipeVolume = 1.0;

        ImpulseResponse *m_generated = nullptr;
    };

} /* namespace es_script */

#endif /* ATG_ENGINE_SIM_PIPE_IMPULSE_RESPONSE_NODE_H */

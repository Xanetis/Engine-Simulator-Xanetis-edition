#ifndef ATG_ENGINE_SIM_EXHAUST_IR_GENERATOR_H
#define ATG_ENGINE_SIM_EXHAUST_IR_GENERATOR_H

// Impulse responses computed from exhaust pipe geometry (Xan & Claude).
//
// The stock simulator colours the exhaust sound with recorded IR files, so pipe
// length and silencers have no audible effect. This generates the IR instead:
// a one-dimensional waveguide (linear acoustics) between the engine side and the
// open tailpipe.
//   - Tailpipe: low frequencies reflect back (inverted), high frequencies
//     radiate; the crossover follows the pipe radius.
//   - Engine side: partial in-phase reflection (closed valves, collector).
//   - Wall losses per round trip, stronger for long and narrow pipes.
//   => quarter-wave resonances at odd multiples of c / (4 L).
//   - Muffler: absorbs reflections (less drone), low-passes and attenuates the
//     output, adds a short chamber tail.
//   - Catalytic converter: weaker engine-side reflection, slight HF damping.
// Not modelled: non-linear effects (pops, crackle), branching, mean flow.

#include <cstdint>
#include <vector>

class ExhaustIrGenerator {
    public:
        struct Parameters {
            double length = 3.0;            // [m] collector to tailpipe
            double diameter = 0.0635;       // [m]
            double muffler = 0.0;           // 0 = none (straight pipe) .. 1 = heavy
            double cat = 0.0;               // 0 = none .. 1 = catalytic converter
            double resonator = 0.0;         // 0..1, notches the main drone
            double reverb = 0.0;            // 0..1, outdoor ambience tail
            double metal = -1.0;            // 0..1 steel shell ringing, < 0 = automatic (0.5 x (1 - muffler))
            double speedOfSound = 480.0;    // [m/s] hot exhaust gas (~600 K)
            double sampleRate = 44100.0;
            double duration = 0.22;         // [s] (the synthesizer uses <= 10000 samples)
        };

        // Returns the IR as 16-bit samples (peak ~ -0.3 dBFS). *volume receives
        // the synthesizer volume that gives the same energy as the stock
        // "mild_exhaust" IR at volume 0.01, so levels stay comparable.
        static std::vector<int16_t> generate(const Parameters &params, double *volume);
};

#endif /* ATG_ENGINE_SIM_EXHAUST_IR_GENERATOR_H */

#ifndef ATG_ENGINE_SIM_TURBO_SOUND_H
#define ATG_ENGINE_SIM_TURBO_SOUND_H

// Procedural turbo / supercharger sound layer (Xan & Claude).
//
// Port of claude_tools/scripts/turbo_synth.py: compressor whistle (optionally two
// slightly mismatched turbos), intake whoosh, blow-off valve hiss with an onset
// thump, and compressor-surge flutter for setups without a blow-off valve.
// Driven per audio sample by four control signals that the simulator writes
// into extra synthesizer input channels (so they stay in sync with the engine).

#include <cstdint>

class TurboSound {
    public:
        struct Parameters {
            float whistleFrequency = 2950.0f;  // [Hz] at full spool
            float whistleVolume = 1.0f;        // multipliers on the default mix
            float whooshVolume = 1.0f;
            float bovVolume = 1.0f;
            float flutterVolume = 1.0f;
            bool twin = false;                 // two slightly detuned turbos
        };

        // Control inputs, each roughly 0..1.
        struct Controls {
            float spool = 0;   // shaft speed (turbo) or engine speed share (supercharger)
            float load = 0;    // manifold / inlet pressure
            float vent = 0;    // blow-off valve dump intensity
            float surge = 0;   // compressor surge intensity (no BOV)
        };

        enum { ControlCount = 4 };

    public:
        TurboSound();

        void initialize(const Parameters &params, float sampleRate);

        // One output sample, nominally within -1..1 (relative to the engine's RMS).
        float sample(const Controls &controls);

    protected:
        struct BandPass {
            float b0 = 0, b2 = 0, a1 = 0, a2 = 0;
            float x1 = 0, x2 = 0, y1 = 0, y2 = 0;

            void set(float fc, float q, float fs);
            float f(float x);
        };

        float noise();

        Parameters m_params;
        float m_fs;
        uint32_t m_rng;

        // Smoothed controls
        Controls m_c;

        double m_time;
        double m_whistlePhase[2];
        double m_tuPhase;
        double m_flutterPhase;
        float m_turbulence;
        float m_lastVent;
        float m_onsetEnv;
        int m_counter;

        BandPass m_whoosh;
        BandPass m_hissHigh;
        BandPass m_hissLow;
        BandPass m_hissSweep;
        BandPass m_thump;
        BandPass m_chatter;
};

#endif /* ATG_ENGINE_SIM_TURBO_SOUND_H */

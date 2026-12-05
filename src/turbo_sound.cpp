#include "../include/turbo_sound.h"

#include <algorithm>
#include <cmath>

namespace {
    constexpr double Pi = 3.14159265358979323846;

    float clamp01(float x) { return std::min(1.0f, std::max(0.0f, x)); }
}

void TurboSound::BandPass::set(float fc, float q, float fs) {
    // RBJ band-pass, 0 dB peak gain.
    fc = std::min(std::max(fc, 20.0f), 0.45f * fs);
    const float w0 = (float)(2 * Pi * fc / fs);
    const float alpha = std::sin(w0) / (2 * q);
    const float a0 = 1 + alpha;
    b0 = alpha / a0;
    b2 = -alpha / a0;
    a1 = -2 * std::cos(w0) / a0;
    a2 = (1 - alpha) / a0;
}

float TurboSound::BandPass::f(float x) {
    const float y = b0 * x + b2 * x2 - a1 * y1 - a2 * y2;
    x2 = x1; x1 = x;
    y2 = y1; y1 = y;
    if (std::fpclassify(y1) == FP_SUBNORMAL) y1 = 0;
    if (std::fpclassify(y2) == FP_SUBNORMAL) y2 = 0;
    return y;
}

TurboSound::TurboSound() {
    m_fs = 44100;
    m_rng = 0x2611u;
    m_time = 0;
    m_whistlePhase[0] = m_whistlePhase[1] = 0;
    m_tuPhase = 0;
    m_flutterPhase = 0;
    m_turbulence = 0;
    m_lastVent = 0;
    m_onsetEnv = 0;
    m_counter = 0;
}

void TurboSound::initialize(const Parameters &params, float sampleRate) {
    m_params = params;
    m_fs = sampleRate;

    // Fixed filters (centre = geometric mean of the band in the Python version).
    m_hissHigh.set(4100.0f, 0.55f, m_fs);   // ~1800-9500 Hz
    m_hissLow.set(1040.0f, 0.9f, m_fs);     // ~600-1800 Hz
    m_thump.set(245.0f, 0.65f, m_fs);       // ~120-500 Hz
    m_chatter.set(1080.0f, 0.6f, m_fs);     // ~450-2600 Hz
    m_whoosh.set(900.0f, 0.8f, m_fs);
    m_hissSweep.set(2500.0f, 0.8f, m_fs);
}

float TurboSound::noise() {
    // xorshift32 -> uniform in [-1, 1], scaled to ~unit variance
    m_rng ^= m_rng << 13;
    m_rng ^= m_rng >> 17;
    m_rng ^= m_rng << 5;
    const float u = (float)(m_rng & 0xFFFFFF) / (float)0xFFFFFF;
    return (2.0f * u - 1.0f) * 1.732f;
}

float TurboSound::sample(const Controls &in) {
    const float dt = 1.0f / m_fs;

    // Smooth the control signals (~5 ms) so frame-rate steps do not click.
    const float a = 1.0f - std::exp(-dt / 0.005f);
    m_c.spool += (std::max(0.0f, in.spool) - m_c.spool) * a;
    m_c.load += (clamp01(in.load) - m_c.load) * a;
    m_c.vent += (clamp01(in.vent) - m_c.vent) * a;
    m_c.surge += (clamp01(in.surge) - m_c.surge) * a;

    const float w = std::min(m_c.spool, 1.2f);
    const float load = m_c.load;
    m_time += dt;

    // Time-varying filters, updated every 32 samples.
    if ((m_counter++ & 31) == 0) {
        m_whoosh.set(900.0f + 3800.0f * w, 0.8f, m_fs);
        m_hissSweep.set(2500.0f + 2500.0f * std::pow(m_c.vent, 0.8f), 0.8f, m_fs);
    }

    // Slow air turbulence (~15 Hz) modulating the whistle.
    m_turbulence += (noise() - m_turbulence) * (1.0f - std::exp(-dt * 2.0f * (float)Pi * 15.0f));

    // ---- compressor whistle ------------------------------------------------
    float whistle = 0;
    const int turbos = m_params.twin ? 2 : 1;
    const float baseFreq = m_params.whistleFrequency * (0.08f + 0.92f * w);
    for (int k = 0; k < turbos; ++k) {
        const float mis = (k == 0) ? 1.0f : 0.9955f;
        const float wob = (k == 0) ? 0.7f : 0.53f;
        const float f = baseFreq * mis * (1.0f + 0.003f * (float)std::sin(2 * Pi * wob * m_time + k));
        m_whistlePhase[k] += 2 * Pi * f * dt;
        if (m_whistlePhase[k] > 2 * Pi * 1000) m_whistlePhase[k] -= 2 * Pi * 1000;
        const double ph = m_whistlePhase[k];
        whistle += (float)(0.60 * std::sin(ph) + 0.28 * std::sin(2 * ph + 0.4)
            + 0.10 * std::sin(3 * ph + 1.1) + 0.03 * std::sin(6 * ph));
    }
    whistle /= (float)turbos;
    whistle *= w * w * (0.45f + 0.55f * load);
    whistle *= 1.0f + 0.15f * m_turbulence;

    // ---- intake whoosh --------------------------------------------------------
    const float whoosh = m_whoosh.f(noise()) * w * w * (0.25f + 0.75f * load);

    // ---- blow-off valve ---------------------------------------------------------
    const float envBov = std::pow(m_c.vent, 0.8f);
    float bov = 0;
    {
        const float hiss = m_hissHigh.f(noise()) + 0.45f * m_hissLow.f(noise());
        const float sweep = m_hissSweep.f(noise());
        bov = (0.75f * hiss + 0.5f * sweep) * envBov;

        // Onset thump where the valve opens.
        const float rise = std::max(0.0f, envBov - m_lastVent);
        m_lastVent = envBov;
        m_onsetEnv = m_onsetEnv * std::exp(-dt / 0.008f) + rise * 8.0f;
        bov += m_thump.f(noise()) * std::min(m_onsetEnv, 2.0f) * 0.6f;
    }

    // ---- compressor surge flutter ("tiu-tiu-tiu") ------------------------------
    // Each surge cycle is a short chirp that starts high and drops in pitch
    // ("tiu"); cycles slow down and fade as the trapped pressure bleeds away.
    float flutter = 0;
    if (m_c.surge > 0.005f) {
        const float rate = 6.0f + 10.0f * m_c.surge;
        const double previous = m_flutterPhase;
        m_flutterPhase += rate * dt;
        if (std::floor(m_flutterPhase) != std::floor(previous)) {
            m_tuPhase = 0;  // new chirp starts in phase (clean attack)
        }
        const float frac = (float)(m_flutterPhase - std::floor(m_flutterPhase));
        const float tp = frac / rate;  // seconds since this chirp started

        // Pitch: from fTop down towards fEnd within ~40 ms.
        const float fTop = 1100.0f + 900.0f * std::min(w, 1.0f);
        const float fEnd = 0.45f * fTop;
        const float f = fEnd + (fTop - fEnd) * std::exp(-tp / 0.04f);
        m_tuPhase += 2 * Pi * f * dt;

        const float attack = std::min(1.0f, tp / 0.003f);
        const float pulse = (frac < 0.75f) ? attack * std::exp(-tp / 0.07f) : 0.0f;

        // Breathy part: noise band-passed around the chirp pitch.
        if ((m_counter & 31) == 1) m_chatter.set(f, 3.0f, m_fs);
        const float breath = m_chatter.f(noise());

        const float tone = (float)(std::sin(m_tuPhase) + 0.25 * std::sin(2 * m_tuPhase + 0.3));
        flutter = (0.8f * tone + 0.6f * breath) * pulse * std::pow(m_c.surge, 0.8f);
        whistle *= 0.55f + 0.45f * pulse;
    }
    else {
        m_chatter.f(noise());
    }

    // Levels relative to the engine RMS (from the chat mix: whistle 0.13,
    // whoosh 0.07, BOV ~0.6-0.85, flutter 0.75 of the engine at full load).
    return 0.30f * m_params.whistleVolume * whistle
        + 0.12f * m_params.whooshVolume * whoosh
        + 1.40f * m_params.bovVolume * bov
        + 1.80f * m_params.flutterVolume * flutter;
}

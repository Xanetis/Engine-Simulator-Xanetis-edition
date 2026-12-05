#ifndef ATG_ENGINE_SIM_RASP_FILTER_H
#define ATG_ENGINE_SIM_RASP_FILTER_H

// Non-linear steepening of exhaust pressure waves (Xan & Claude).
//
// Large pressure pulses travel faster at their crests than in their troughs, so
// over the length of an open pipe the front of each pulse steepens towards a
// shock: the tearing, raspy edge of a loud straight pipe. Emulated as an
// amplitude-dependent delay (a discrete form of the Burgers/Fubini solution):
// high instantaneous pressure is read from a shorter delay than low pressure,
// with the depth scaled by engine load so it fades at idle and on overrun.
// At high settings the waveform folds over (shock), adding crackle.

#include <algorithm>
#include <cmath>
#include <cstdint>

class RaspFilter {
    public:
        // x: exhaust signal, amount: 0..1, load: manifold pressure in atm.
        float f(float x, float amount, float load) {
            m_buffer[m_write & Mask] = x;

            // ~15 ms RMS follower: steepening depends on the pulse shape, not on
            // the arbitrary units of the signal.
            m_energy += (x * x - m_energy) * 0.0015f;
            const float rms = std::sqrt(m_energy) + 1e-20f;
            const float xn = (std::max)(-3.0f, (std::min)(3.0f, x / rms));

            const float l = (std::max)(0.0f, (std::min)(load, 2.5f));
            const float beta = amount * 48.0f * l * l;      // [samples]
            const float delay = (std::max)(2.0f, (std::min)(120.0f, 2.0f + beta * (1.0f - xn / 3.0f)));

            // Integer + fractional delay (an absolute float position would lose
            // precision after a few minutes of audio).
            const int whole = (int)delay;
            const float frac = delay - (float)whole;
            const float a = m_buffer[(m_write - whole) & Mask];
            const float b = m_buffer[(m_write - whole - 1) & Mask];
            const float y = a * (1.0f - frac) + b * frac;

            m_write = (m_write + 1) & Mask;
            return y;
        }

    private:
        static constexpr int Size = 256;
        static constexpr int Mask = Size - 1;

        float m_buffer[Size] = {};
        int m_write = 0;
        float m_energy = 0;
};

#endif /* ATG_ENGINE_SIM_RASP_FILTER_H */

#include "../include/exhaust_ir_generator.h"

#include <algorithm>
#include <cmath>

namespace {
    constexpr double Pi = 3.14159265358979323846;

    // Energy of the stock new/mild_exhaust.wav (16-bit sum of squares), used at
    // volume 0.01 in the IR library: the level reference for generated IRs.
    constexpr double ReferenceEnergy = 4.98e11;
    constexpr double ReferenceVolume = 0.01;

    struct OnePoleLowPass {
        double a = 1.0, y = 0.0;
        void set(double fc, double fs) { a = 1.0 - std::exp(-2 * Pi * fc / fs); }
        double f(double x) { y += a * (x - y); return y; }
    };

    struct Biquad {
        double b0 = 1, b1 = 0, b2 = 0, a1 = 0, a2 = 0;
        double x1 = 0, x2 = 0, y1 = 0, y2 = 0;

        void lowPass(double fc, double q, double fs) {
            const double w0 = 2 * Pi * fc / fs, alpha = std::sin(w0) / (2 * q), cw = std::cos(w0);
            const double a0 = 1 + alpha;
            b0 = (1 - cw) / 2 / a0; b1 = (1 - cw) / a0; b2 = b0;
            a1 = -2 * cw / a0; a2 = (1 - alpha) / a0;
        }

        void notch(double fc, double q, double fs) {
            const double w0 = 2 * Pi * fc / fs, alpha = std::sin(w0) / (2 * q), cw = std::cos(w0);
            const double a0 = 1 + alpha;
            b0 = 1 / a0; b1 = -2 * cw / a0; b2 = 1 / a0;
            a1 = -2 * cw / a0; a2 = (1 - alpha) / a0;
        }

        void highPass(double fc, double q, double fs) {
            const double w0 = 2 * Pi * fc / fs, alpha = std::sin(w0) / (2 * q), cw = std::cos(w0);
            const double a0 = 1 + alpha;
            b0 = (1 + cw) / 2 / a0; b1 = -(1 + cw) / a0; b2 = b0;
            a1 = -2 * cw / a0; a2 = (1 - alpha) / a0;
        }

        void bandPass(double fc, double q, double fs) {
            const double w0 = 2 * Pi * fc / fs, alpha = std::sin(w0) / (2 * q), cw = std::cos(w0);
            const double a0 = 1 + alpha;
            b0 = alpha / a0; b1 = 0; b2 = -alpha / a0;
            a1 = -2 * cw / a0; a2 = (1 - alpha) / a0;
        }

        double f(double x) {
            const double y = b0 * x + b1 * x1 + b2 * x2 - a1 * y1 - a2 * y2;
            x2 = x1; x1 = x; y2 = y1; y1 = y;
            return y;
        }
    };

    double clampd(double x, double lo, double hi) { return std::min(hi, std::max(lo, x)); }
}

std::vector<int16_t> ExhaustIrGenerator::generate(const Parameters &p, double *volume) {
    const double fs = p.sampleRate;
    const int n = std::max(64, (int)std::round(p.duration * fs));

    const double c = clampd(p.speedOfSound, 250.0, 700.0);
    const double length = clampd(p.length, 0.1, 20.0);
    const double diameter = clampd(p.diameter, 0.015, 0.2);
    const double radius = diameter / 2;
    const double muffler = clampd(p.muffler, 0.0, 1.0);
    const double cat = clampd(p.cat, 0.0, 1.0);
    const double resonator = clampd(p.resonator, 0.0, 1.0);
    const double reverb = clampd(p.reverb, 0.0, 1.0);
    const double dRatio = diameter / 0.0635;  // relative to a 2.5" pipe

    // ---- waveguide -----------------------------------------------------------
    const double roundTrip = 2.0 * length / c * fs;  // [samples]

    // Tailpipe: only the low end reflects (inverted); the fast, hot exhaust jet
    // and the radiation at the end let the mid and high frequencies out. Mid
    // reflections were what made the pipe sound like a hollow plastic tube
    // (a regular comb of echoes in 200-1500 Hz), so the reflection crossover sits
    // low (~500 Hz for 2.5") with a 12 dB/oct slope. The drone (quarter-wave
    // resonances in the bass) stays. A muffler absorbs part of the reflection.
    OnePoleLowPass openLp, openLp2;
    const double reflectCutoff = clampd(0.22 * c / (2 * Pi * radius), 150.0, 1500.0);
    openLp.set(reflectCutoff, fs);
    openLp2.set(reflectCutoff, fs);
    const double gOpen = 0.75 * (1.0 - 0.6 * muffler);

    // Engine side: valves/collector reflect in phase; a cat absorbs some of it.
    const double rSource = 0.85 * (1.0 - 0.35 * cat);

    // Wall losses for the round trip: broadband + high-frequency.
    const double gLoss = std::exp(-0.012 * 2.0 * length / dRatio);
    OnePoleLowPass lossLp;
    lossLp.set(clampd(9000.0 * dRatio / std::sqrt(length), 400.0, 18000.0), fs);
    OnePoleLowPass catLp;
    catLp.set(16000.0 * std::pow(6000.0 / 16000.0, cat), fs);

    // The IR is the pipe's response to a sharp pulse. How sharp the real
    // blowdown pulse is depends on load and rpm; the synthesizer shapes that
    // before the convolution (see Synthesizer, "blowdown").
    std::vector<double> reflected(n, 0.0);
    std::vector<double> out(n, 0.0);
    for (int i = 0; i < n; ++i) {
        const double input = (i == 0) ? 1.0 : 0.0;

        // Wave that left the tailpipe end one round trip ago and came back.
        double returning = 0.0;
        const double t = i - roundTrip;
        if (t >= 0) {
            const int i0 = (int)std::floor(t);
            const double frac = t - i0;
            const double r0 = reflected[i0];
            const double r1 = (i0 + 1 < i) ? reflected[i0 + 1] : 0.0;
            returning = r0 * (1 - frac) + r1 * frac;
        }
        returning = catLp.f(lossLp.f(returning * gLoss));

        const double arriving = input + rSource * returning;
        const double r = -gOpen * openLp2.f(openLp.f(arriving));
        reflected[i] = r;

        // Listener close to the tailpipe (how exhausts are recorded): near-field
        // pressure follows the in-pipe wave, so the low end is only partly
        // cancelled by the reflection (far field would be arriving + r).
        out[i] = arriving + 0.5 * r;
    }

    // ---- pipe tone -----------------------------------------------------------
    // One-way travel loses some of the top end (wall friction, bends): longer
    // and narrower pipes sound darker.
    {
        Biquad tone;
        tone.lowPass(clampd(6000.0 / std::sqrt(length) * std::sqrt(dRatio), 1500.0, 10000.0), 0.5, fs);
        for (double &v : out) v = tone.f(v);
    }

    // ---- metal pipe walls -------------------------------------------------------
    // A steel shell rings in many lightly damped, inharmonic modes (~2-11 kHz,
    // lower for wider pipes) that last tens of milliseconds: that sustained
    // shimmer is what makes an exhaust sound like metal rather than plastic
    // (plastic damps its wall vibration within a couple of milliseconds).
    // Amount: "metal" 0..1 (negative = automatic, 0.5 x (1 - muffler)); the muffler
    // packing damps it further.
    {
        // Automatic: 0.5 for an open pipe (1.0 already sounds like a box of nails).
        const double metal = (p.metal < 0)
            ? 0.5 * (1.0 - muffler)
            : clampd(p.metal, 0.0, 1.0) * (1.0 - 0.7 * muffler);
        if (metal > 0.001) {
            double peak = 0;
            for (double v : out) peak = std::max(peak, std::abs(v));

            const double scaleF = std::pow(1.0 / dRatio, 0.3);
            // Kept above ~2 kHz: ringing in the mids reads as a hollow tube, not metal.
            const double modes[] = { 2200.0, 2850.0, 3500.0, 4250.0, 5100.0,
                                     6000.0, 7000.0, 8100.0, 9300.0, 10600.0 };
            const double levels[] = { 0.9, 1.0, 0.95, 0.85, 0.75, 0.65, 0.55, 0.45, 0.4, 0.35 };
            std::vector<double> ring(n, 0.0);
            for (int k = 0; k < 10; ++k) {
                Biquad mode;
                mode.bandPass(modes[k] * scaleF, 120.0, fs);   // decay ~10-30 ms
                for (int i = 0; i < n; ++i) ring[i] += levels[k] * mode.f(out[i]);
            }

            double ringPeak = 0;
            for (double v : ring) ringPeak = std::max(ringPeak, std::abs(v));
            const double g = (ringPeak > 0) ? 0.30 * metal * peak / ringPeak : 0.0;
            for (int i = 0; i < n; ++i) out[i] += g * ring[i];
        }
    }

    // ---- muffler ----------------------------------------------------------------
    if (muffler > 0.001) {
        Biquad lp;
        lp.lowPass(6000.0 * std::pow(350.0 / 6000.0, muffler), 0.707, fs);
        for (double &v : out) v = lp.f(v);

        // Chamber tail: a few short, alternating reflections.
        const double delaysMs[] = { 1.7, 2.9, 4.3, 6.1 };
        const double gains[] = { 0.45, -0.35, 0.25, -0.18 };
        std::vector<double> dry = out;
        for (int k = 0; k < 4; ++k) {
            const int d = (int)std::round(delaysMs[k] * 1e-3 * fs);
            for (int i = d; i < n; ++i) out[i] += muffler * gains[k] * dry[i - d];
        }
    }

    // ---- resonator: notch on the fundamental drone --------------------------
    if (resonator > 0.001) {
        Biquad notch;
        notch.notch(c / (4.0 * length), 3.0, fs);
        for (double &v : out) v = (1 - resonator) * v + resonator * notch.f(v);
    }

    // ---- ambience ----------------------------------------------------------------
    if (reverb > 0.001) {
        double peak = 0;
        for (double v : out) peak = std::max(peak, std::abs(v));
        uint32_t rng = 0x5eed1u;
        OnePoleLowPass tone;
        tone.set(3000.0, fs);
        const int start = (int)(0.005 * fs);
        for (int i = start; i < n; ++i) {
            rng ^= rng << 13; rng ^= rng >> 17; rng ^= rng << 5;
            const double u = 2.0 * (double)(rng & 0xFFFFFF) / (double)0xFFFFFF - 1.0;
            const double envelope = std::exp(-(i - start) / (0.12 * fs));
            out[i] += reverb * 0.06 * peak * envelope * tone.f(u);
        }
    }

    // ---- DC block, fade-out, normalize ------------------------------------------
    Biquad dc;
    dc.highPass(25.0, 0.707, fs);
    for (double &v : out) v = dc.f(v);

    const int fade = std::min(n / 4, (int)(0.02 * fs));
    for (int i = 0; i < fade; ++i) out[n - 1 - i] *= (double)i / fade;

    double peak = 0;
    for (double v : out) peak = std::max(peak, std::abs(v));
    const double scale = (peak > 0) ? 32000.0 / peak : 0.0;

    std::vector<int16_t> samples(n);
    double energy = 0;
    for (int i = 0; i < n; ++i) {
        const double s = std::round(out[i] * scale);
        samples[i] = (int16_t)clampd(s, -32767.0, 32767.0);
        energy += (double)samples[i] * samples[i];
    }

    if (volume != nullptr) {
        *volume = (energy > 0)
            ? ReferenceVolume * std::sqrt(ReferenceEnergy / energy)
            : ReferenceVolume;
    }

    return samples;
}

#include "../include/synthesizer.h"

#include "../include/utilities.h"
#include "../include/delta.h"

#include <cassert>
#include <cmath>
#include <cstdlib>
#include <algorithm>

#undef min
#undef max

Synthesizer::Synthesizer() {
    m_inputChannels = nullptr;
    m_inputChannelCount = 0;
    m_audioChannelCount = 0;
    m_auxChannelCount = 0;
    m_turboEnabled = false;
    m_rasp = nullptr;
    m_dryMix = nullptr;
    m_inputBufferSize = 0;
    m_inputWriteOffset = 0.0;
    m_inputSamplesRead = 0;

    m_audioBufferSize = 0;

    m_inputSampleRate = 0.0;
    m_audioSampleRate = 0.0;

    m_lastInputSampleOffset = 0.0;

    m_run = true;
    m_thread = nullptr;
    m_filters = nullptr;
}

Synthesizer::~Synthesizer() {
    assert(m_inputChannels == nullptr);
    assert(m_thread == nullptr);
    assert(m_filters == nullptr);
}

void Synthesizer::initialize(const Parameters &p) {
    m_audioChannelCount = p.inputChannelCount;
    m_auxChannelCount = p.auxChannelCount;
    m_inputChannelCount = p.inputChannelCount + p.auxChannelCount;
    m_turboEnabled = false;
    m_rasp = new float[m_audioChannelCount];
    m_dryMix = new float[m_audioChannelCount];
    for (int i = 0; i < m_audioChannelCount; ++i) { m_rasp[i] = 0.0f; m_dryMix[i] = 0.0f; }
    m_inputBufferSize = p.inputBufferSize;
    m_inputWriteOffset = p.inputBufferSize;
    m_audioBufferSize = p.audioBufferSize;
    m_inputSampleRate = p.inputSampleRate;
    m_audioSampleRate = p.audioSampleRate;
    m_audioParameters = p.initialAudioParameters;

    m_inputSamplesRead = 0;

    m_inputWriteOffset = 0;
    m_processed = true;

    m_audioBuffer.initialize(p.audioBufferSize);
    m_inputChannels = new InputChannel[m_inputChannelCount];
    for (int i = 0; i < m_inputChannelCount; ++i) {
        m_inputChannels[i].transferBuffer = new float[p.inputBufferSize];
        m_inputChannels[i].data.initialize(p.inputBufferSize);
    }

    m_filters = new ProcessingFilters[m_inputChannelCount];
    for (int i = 0; i < m_inputChannelCount; ++i) {
        m_filters[i].airNoiseLowPass.setCutoffFrequency(
            m_audioParameters.airNoiseFrequencyCutoff, m_audioSampleRate);

        m_filters[i].derivative.m_dt = 1 / m_audioSampleRate;

        m_filters[i].inputDcFilter.setCutoffFrequency(10.0);
        m_filters[i].inputDcFilter.m_dt = 1 / m_audioSampleRate;

        m_filters[i].jitterFilter.initialize(
            10,
            m_audioParameters.inputSampleNoiseFrequencyCutoff,
            m_audioSampleRate);

        m_filters[i].antialiasing.setCutoffFrequency(1900.0f, m_audioSampleRate);
    }

    m_levelingFilter.p_target = m_audioParameters.levelerTarget;
    m_levelingFilter.p_maxLevel = m_audioParameters.levelerMaxGain;
    m_levelingFilter.p_minLevel = m_audioParameters.levelerMinGain;
    m_antialiasing.setCutoffFrequency(m_audioSampleRate * 0.45f, m_audioSampleRate);

    for (int i = 0; i < m_audioBufferSize; ++i) {
        m_audioBuffer.write(0);
    }

    m_pipeEnabled = false;
}

void Synthesizer::setPipeAudioInput(bool enabled, double sampleRate) {
    std::lock_guard<std::mutex> lock(m_lock0);
    m_pipeEnabled = enabled && sampleRate > 0;
    if (!m_pipeEnabled) return;

    // Windowed sinc (Blackman), cutoff 0.45 of the lower of the two rates.
    m_pipeStep = sampleRate / m_audioSampleRate;
    const double fc = 0.45 * std::min(sampleRate, (double)m_audioSampleRate) / sampleRate;
    const double pi = 3.14159265358979323846;
    const int L = PipeTaps;
    m_pipeKernel.assign((size_t)(PipePhases + 1) * 2 * L, 0.0f);
    for (int ph = 0; ph <= PipePhases; ++ph) {
        const double frac = (double)ph / PipePhases;
        for (int t = 0; t < 2 * L; ++t) {
            const double u = frac + (L - 1) - t;     // output position minus tap position
            const double a = 2 * pi * fc * u;
            const double sinc = (std::abs(a) < 1e-12) ? 1.0 : std::sin(a) / a;
            const double w = 0.5 + u / (2.0 * L);
            const double win = 0.42 - 0.5 * std::cos(2 * pi * w) + 0.08 * std::cos(4 * pi * w);
            m_pipeKernel[(size_t)ph * 2 * L + t] = (float)(2 * fc * sinc * win);
        }
    }
    m_pipeHistory.assign(L, 0.0f);
    m_pipePos = L;
    m_pipeAudio.destroy();
    m_pipeAudio.initialize(m_inputBufferSize);
    m_pipeTransfer.assign(m_inputBufferSize, 0.0f);
    m_pipeEnvelope = 0.0;
    m_pipeRelease = std::exp(-1.0 / (1.0 * m_audioSampleRate));   // ~1 s

    if (const char *mix = std::getenv("ESPIPEMIX")) {
        m_audioParameters.pipeMix = std::max(0.0f, std::min(1.0f, (float)std::atof(mix)));
    }
}

void Synthesizer::writePipeAudio(const float *pressure, int count) {
    if (!m_pipeEnabled) return;
    const int L = PipeTaps;
    m_pipeHistory.insert(m_pipeHistory.end(), pressure, pressure + count);
    while (true) {
        const double i0d = std::floor(m_pipePos);
        const long long i0 = (long long)i0d;
        if (i0 + L >= (long long)m_pipeHistory.size()) break;
        const int ph = (int)std::lround((m_pipePos - i0d) * PipePhases);
        const float *h = &m_pipeKernel[(size_t)ph * 2 * L];
        const float *x = &m_pipeHistory[(size_t)(i0 - L + 1)];
        float acc = 0;
        for (int t = 0; t < 2 * L; ++t) acc += h[t] * x[t];
        m_pipeAudio.write(acc);
        m_pipePos += m_pipeStep;
    }
    const long long drop = (long long)std::floor(m_pipePos) - L + 1;
    if (drop > 0) {
        m_pipeHistory.erase(m_pipeHistory.begin(), m_pipeHistory.begin() + drop);
        m_pipePos -= (double)drop;
    }
}

void Synthesizer::initializeImpulseResponse(
    const int16_t *impulseResponse,
    unsigned int samples,
    float volume,
    int index)
{
    unsigned int clippedLength = 0;
    for (unsigned int i = 0; i < samples; ++i) {
        if (std::abs(impulseResponse[i]) > 100) {
            clippedLength = i + 1;
        }
    }

    const unsigned int sampleCount = std::min(10000U, clippedLength);
    m_filters[index].convolution.initialize(sampleCount);
    for (unsigned int i = 0; i < sampleCount; ++i) {
        m_filters[index].convolution.getImpulseResponse()[i] =
            volume * impulseResponse[i] / INT16_MAX;
    }
}

void Synthesizer::startAudioRenderingThread() {
    m_run = true;
    m_thread = new std::thread(&Synthesizer::audioRenderingThread, this);
}

void Synthesizer::endAudioRenderingThread() {
    if (m_thread != nullptr) {
        m_run = false;
        endInputBlock();

        m_thread->join();
        delete m_thread;

        m_thread = nullptr;
    }
}

void Synthesizer::destroy() {
    m_audioBuffer.destroy();
    m_pipeAudio.destroy();
    m_pipeEnabled = false;

    for (int i = 0; i < m_inputChannelCount; ++i) {
        m_inputChannels[i].data.destroy();
        m_filters[i].convolution.destroy();
    }

    delete[] m_inputChannels;
    delete[] m_filters;
    delete[] m_rasp;
    delete[] m_dryMix;

    m_inputChannels = nullptr;
    m_filters = nullptr;
    m_rasp = nullptr;
    m_dryMix = nullptr;

    m_inputChannelCount = 0;
}

int Synthesizer::readAudioOutput(int samples, int16_t *buffer) {
    std::lock_guard<std::mutex> lock(m_lock0);

    const int newDataLength = m_audioBuffer.size();
    if (newDataLength >= samples) {
        m_audioBuffer.readAndRemove(samples, buffer);
    }
    else {
        m_audioBuffer.readAndRemove(newDataLength, buffer);
        memset(
            buffer + newDataLength,
            0,
            sizeof(int16_t) * ((size_t)samples - newDataLength));
    }
    
    const int samplesConsumed = std::min(samples, newDataLength);

    return samplesConsumed;
}

void Synthesizer::waitProcessed() {
    {
        std::unique_lock<std::mutex> lk(m_lock0);
        m_cv0.wait(lk, [this] { return m_processed; });
    }
}

void Synthesizer::writeInput(const double *data) {
    m_inputWriteOffset += (double)m_audioSampleRate / m_inputSampleRate;
    if (m_inputWriteOffset >= (double)m_inputBufferSize) {
        m_inputWriteOffset -= (double)m_inputBufferSize;
    }

    for (int i = 0; i < m_inputChannelCount; ++i) {
        RingBuffer<float> &buffer = m_inputChannels[i].data;
        const double lastInputSample = m_inputChannels[i].lastInputSample;
        const size_t baseIndex = buffer.writeIndex();
        const double distance =
            inputDistance(m_inputWriteOffset, m_lastInputSampleOffset);
        double s =
            inputDistance(baseIndex, m_lastInputSampleOffset);
        for (; s <= distance; s += 1.0) {
            if (s >= m_inputBufferSize) s -= m_inputBufferSize;

            const double f = s / distance;
            const double sample = lastInputSample * (1 - f) + data[i] * f;

            buffer.write(m_filters[i].antialiasing.fast_f(static_cast<float>(sample)));
        }

        m_inputChannels[i].lastInputSample = data[i];
    }

    m_lastInputSampleOffset = m_inputWriteOffset;
}

void Synthesizer::endInputBlock() {
    std::unique_lock<std::mutex> lk(m_inputLock); 

    for (int i = 0; i < m_inputChannelCount; ++i) {
        m_inputChannels[i].data.removeBeginning(m_inputSamplesRead);
    }
    if (m_pipeEnabled) {
        m_pipeAudio.removeBeginning(m_inputSamplesRead);
    }

    if (m_inputChannelCount != 0) {
        m_latency = m_inputChannels[0].data.size();
    }
    
    m_inputSamplesRead = 0;
    m_processed = false;

    lk.unlock();
    m_cv0.notify_one();
}

void Synthesizer::audioRenderingThread() {
    while (m_run) {
        renderAudio();
    }
}

#undef max
void Synthesizer::renderAudio() {
    std::unique_lock<std::mutex> lk0(m_lock0);

    m_cv0.wait(lk0, [this] {
        const bool inputAvailable =
            m_inputChannels[0].data.size() > 0
            && m_audioBuffer.size() < 2000;
        return !m_run || (inputAvailable && !m_processed);
    });

    int n = std::min(
        std::max(0, 2000 - (int)m_audioBuffer.size()),
        (int)m_inputChannels[0].data.size());
    if (m_pipeEnabled) {
        n = std::min(n, (int)m_pipeAudio.size());
        m_pipeAudio.read(n, m_pipeTransfer.data());
    }

    for (int i = 0; i < m_inputChannelCount; ++i) {
        m_inputChannels[i].data.read(n, m_inputChannels[i].transferBuffer);
    }
    
    m_inputSamplesRead = n;
    m_processed = true;

    lk0.unlock();

    for (int i = 0; i < m_inputChannelCount; ++i) {
        m_filters[i].airNoiseLowPass.setCutoffFrequency(
            static_cast<float>(m_audioParameters.airNoiseFrequencyCutoff), m_audioSampleRate);
        m_filters[i].jitterFilter.setJitterScale(m_audioParameters.inputSampleNoise);
    }

    for (int i = 0; i < n; ++i) {
        m_audioBuffer.write(renderAudio(i));
    }

    m_cv0.notify_one();
}

void Synthesizer::setTurboSound(const TurboSound::Parameters &params) {
    m_turboSound.initialize(params, m_audioSampleRate);
    m_turboEnabled = m_auxChannelCount >= 1 + TurboSound::ControlCount;
}

void Synthesizer::setDryMix(int channel, float dry) {
    if (channel >= 0 && channel < m_audioChannelCount) {
        m_dryMix[channel] = std::max(0.0f, std::min(1.0f, dry));
    }
}

void Synthesizer::setRasp(int channel, float amount) {
    if (channel >= 0 && channel < m_audioChannelCount) {
        m_rasp[channel] = std::max(0.0f, std::min(1.0f, amount));
    }
}

double Synthesizer::getLatency() const {
    return (double)m_latency / m_audioSampleRate;
}

int Synthesizer::inputDelta(int s1, int s0) const {
    return (s1 < s0)
        ? m_inputBufferSize - s0 + s1
        : s1 - s0;
}

double Synthesizer::inputDistance(double s1, double s0) const {
    return (s1 < s0)
        ? (double)m_inputBufferSize - s0 + s1
        : s1 - s0;
}

void Synthesizer::setInputSampleRate(double sampleRate) {
    if (sampleRate != m_inputSampleRate) {
        std::lock_guard<std::mutex> lock(m_lock0);
        m_inputSampleRate = sampleRate;
    }
}

int16_t Synthesizer::renderAudio(int inputSample) {
    const float airNoise = m_audioParameters.airNoise;
    const float dF_F_mix = m_audioParameters.dF_F_mix;
    const float convAmount = m_audioParameters.convolution;

    const float engineLoad = (m_auxChannelCount >= 1)
        ? m_inputChannels[m_audioChannelCount].transferBuffer[inputSample]
        : 1.0f;

    float signal = 0;
    for (int i = 0; i < m_audioChannelCount; ++i) {
        const float r_0 = 2.0 * ((double)rand() / RAND_MAX) - 1.0;

        const float jitteredSample =
            m_filters[i].jitterFilter.fast_f(m_inputChannels[i].transferBuffer[inputSample]);

        const float f_in = jitteredSample;
        const float f_dc = m_filters[i].inputDcFilter.fast_f(f_in);
        const float f = f_in - f_dc;
        const float f_p = m_filters[i].derivative.f(f_in);

        const float noise = 2.0 * ((double)rand() / RAND_MAX) - 1.0;
        const float r =
            m_filters->airNoiseLowPass.fast_f(noise);
        const float r_mixed =
            airNoise * r + (1 - airNoise);

        float v_in =
            f_p * dF_F_mix
            + f * r_mixed * (1 - dF_F_mix);
        if (fpclassify(v_in) == FP_SUBNORMAL) {
            v_in = 0;
        }

        if (m_rasp[i] > 0.0f) {
            v_in = m_filters[i].rasp.f(v_in, m_rasp[i], engineLoad);
        }

        const float conv = convAmount * (1.0f - m_dryMix[i]);
        const float v =
            conv * m_filters[i].convolution.f(v_in)
            + (1 - conv) * v_in;

        signal += v;
    }

    signal = m_antialiasing.fast_f(signal);

    m_levelingFilter.p_target = m_audioParameters.levelerTarget;
    float v_leveled =
        m_levelingFilter.f(signal) * m_audioParameters.volume * m_audioParameters.engineVolume;

    // Pipe sound: fixed gain, then a slow limiter (instant attack, ~1 s release, attenuation
    // only) so that loud engines fit without pumping within a cycle; quiet running stays quiet.
    if (m_pipeEnabled && m_audioParameters.pipeMix > 0.0f) {
        const double x = (double)m_pipeTransfer[inputSample] * m_audioParameters.pipeGain;
        m_pipeEnvelope = std::max(std::abs(x), m_pipeEnvelope * m_pipeRelease);
        const double ceiling = 0.8 * m_audioParameters.levelerTarget;
        const double g = (m_pipeEnvelope > ceiling) ? ceiling / m_pipeEnvelope : 1.0;
        const float pipe = (float)(x * g)
            * m_audioParameters.volume * m_audioParameters.engineVolume;
        const float mix = m_audioParameters.pipeMix;
        v_leveled = (1.0f - mix) * v_leveled + mix * pipe;
    }

    if (m_turboEnabled && m_auxChannelCount >= 1 + TurboSound::ControlCount) {
        const int c0 = m_audioChannelCount + 1;
        TurboSound::Controls controls;
        controls.spool = m_inputChannels[c0 + 0].transferBuffer[inputSample];
        controls.load = m_inputChannels[c0 + 1].transferBuffer[inputSample];
        controls.vent = m_inputChannels[c0 + 2].transferBuffer[inputSample];
        controls.surge = m_inputChannels[c0 + 3].transferBuffer[inputSample];

        // The leveled engine sits at ~0.7 x the leveler target (RMS).
        const float reference = 0.7f * m_audioParameters.levelerTarget
            * m_audioParameters.volume * m_audioParameters.turboVolume;
        v_leveled += reference * m_turboSound.sample(controls);
    }

    // Soft knee above 75% of full scale instead of hard clipping (all engines;
    // the leveler alone often pushes full-throttle peaks past full scale).
    {
        const float knee = 0.75f * INT16_MAX;
        const float a = std::abs(v_leveled);
        if (a > knee) {
            const float headroom = INT16_MAX - knee;
            const float over = (a - knee) / headroom;
            v_leveled = std::copysign(knee + headroom * std::tanh(over), v_leveled);
        }
    }

    int r_int = std::lround(v_leveled);
    if (r_int > INT16_MAX) {
        r_int = INT16_MAX;
    }
    else if (r_int < INT16_MIN) {
        r_int = INT16_MIN;
    }

    return static_cast<int16_t>(r_int);
}

double Synthesizer::getLevelerGain() {
    std::lock_guard<std::mutex> lock(m_lock0);
    return m_levelingFilter.getAttenuation();
}

Synthesizer::AudioParameters Synthesizer::getAudioParameters() {
    std::lock_guard<std::mutex> lock(m_lock0);
    return m_audioParameters;
}

void Synthesizer::setAudioParameters(const AudioParameters &params) {
    std::lock_guard<std::mutex> lock(m_lock0);
    m_audioParameters = params;
}

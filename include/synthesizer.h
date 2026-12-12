#ifndef ATG_ENGINE_SIM_ENGINE_SYNTHESIZER_H
#define ATG_ENGINE_SIM_ENGINE_SYNTHESIZER_H

#include "convolution_filter.h"
#include "leveling_filter.h"
#include "derivative_filter.h"
#include "low_pass_filter.h"
#include "jitter_filter.h"
#include "ring_buffer.h"
#include "butterworth_low_pass_filter.h"
#include "turbo_sound.h"
#include "rasp_filter.h"

#include <cinttypes>
#include <thread>
#include <mutex>
#include <atomic>
#include <condition_variable>
#include <vector>

class Synthesizer {
    public:
        struct AudioParameters {
            float volume = 1.0f;
            float convolution = 1.0f;
            float dF_F_mix = 0.01f;
            float inputSampleNoise = 0.5f;
            float inputSampleNoiseFrequencyCutoff = 10000.0f;
            float airNoise = 1.0f;
            float airNoiseFrequencyCutoff = 2000.0f;
            float levelerTarget = 30000.0f;
            float levelerMaxGain = 1.9f;
            float levelerMinGain = 0.00001f;

            // Stem levels (Xan & Claude): engine and turbo layer, after leveling.
            float engineVolume = 1.0f;
            float turboVolume = 1.0f;

            // Gas-dynamics pipe sound (Xan & Claude): share of it in the output (0 = the
            // synthesizer only, 1 = the pipe only) and its gain (output counts per pascal at 1 m,
            // before its own slow limiter).
            float pipeMix = 0.0f;
            float pipeGain = 400.0f;
        };

        struct Parameters {
            int inputChannelCount = 1;      // audio (exhaust) channels
            int auxChannelCount = 0;        // control channels after them:
                                            //   [0] engine load (manifold pressure, atm)
                                            //   [1..4] turbo sound controls (if any)
            int inputBufferSize = 1024;
            int audioBufferSize = 44100;
            float inputSampleRate = 10000;
            float audioSampleRate = 44100;
            AudioParameters initialAudioParameters;
        };

        struct InputChannel {
            RingBuffer<float> data;
            float *transferBuffer = nullptr;
            double lastInputSample = 0.0f;
        };

        struct ProcessingFilters {
            ConvolutionFilter convolution;
            DerivativeFilter derivative;
            JitterFilter jitterFilter;
            ButterworthLowPassFilter<float> airNoiseLowPass;
            LowPassFilter inputDcFilter;
            ButterworthLowPassFilter<double> antialiasing;
            RaspFilter rasp;
        };

    public:
        Synthesizer();
        ~Synthesizer();

        void initialize(const Parameters &p);
        void initializeImpulseResponse(
            const int16_t *impulseResponse,
            unsigned int samples,
            float volume,
            int index);
        void startAudioRenderingThread();
        void endAudioRenderingThread();
        void destroy();

        int readAudioOutput(int samples, int16_t *buffer);

        void writeInput(const double *data);
        void endInputBlock();

        void waitProcessed();

        void audioRenderingThread();
        void renderAudio();

        double getLatency() const;

        int inputDelta(int s1, int s0) const;
        double inputDistance(double s1, double s0) const;

        void setInputSampleRate(double sampleRate);
        double getInputSampleRate() const { return m_inputSampleRate; }

        int16_t renderAudio(int inputOffset);

        double getLevelerGain();

        // Turbo/supercharger layer, driven by the aux channels (Xan & Claude).
        void setTurboSound(const TurboSound::Parameters &params);

        // Shock-steepening "rasp" on one exhaust channel, 0..1 (Xan & Claude).
        void setRasp(int channel, float amount);

        // Share of the raw (unconvolved) signal mixed next to the IR on one channel,
        // on top of the global convolution level (Xan & Claude).
        void setDryMix(int channel, float dry);
        AudioParameters getAudioParameters();
        void setAudioParameters(const AudioParameters &params);

        // Pipe sound input (Xan & Claude): the tailpipe pressure at 1 m [Pa] at the fluid rate,
        // written once per frame (after the pipe workers are drained, before endInputBlock).
        // Resampled to the audio rate (windowed sinc) and mixed after the leveler.
        void setPipeAudioInput(bool enabled, double sampleRate);
        void writePipeAudio(const float *pressure, int count);
        bool hasPipeAudio() const { return m_pipeEnabled; }
        double getPipeAudioRate() const { return m_pipeEnabled ? m_pipeStep * m_audioSampleRate : 0.0; }

    //protected:
        ButterworthLowPassFilter<float> m_antialiasing;
        LevelingFilter m_levelingFilter;
        InputChannel *m_inputChannels;
        AudioParameters m_audioParameters;
        int m_inputChannelCount;    // audio + aux channels
        int m_audioChannelCount;    // audio (exhaust) channels only
        int m_auxChannelCount;
        TurboSound m_turboSound;
        float *m_rasp;
        float *m_dryMix;
        bool m_turboEnabled;
        int m_inputBufferSize;
        int m_inputSamplesRead;
        int m_latency;
        double m_inputWriteOffset;
        double m_lastInputSampleOffset;

        RingBuffer<int16_t> m_audioBuffer;
        int m_audioBufferSize;

        // Pipe sound (see setPipeAudioInput).
        static constexpr int PipeTaps = 24;       // each side of the resampling kernel
        static constexpr int PipePhases = 512;
        bool m_pipeEnabled = false;
        double m_pipeStep = 1.0;                  // input samples per output sample
        double m_pipePos = 0.0;                   // next output position in m_pipeHistory
        std::vector<float> m_pipeHistory;
        std::vector<float> m_pipeKernel;          // (PipePhases + 1) x (2 PipeTaps)
        RingBuffer<float> m_pipeAudio;
        std::vector<float> m_pipeTransfer;
        double m_pipeEnvelope = 0.0;
        double m_pipeRelease = 1.0;

        float m_inputSampleRate;
        float m_audioSampleRate;

        std::thread *m_thread;
        std::atomic<bool> m_run;
        bool m_processed;

        std::mutex m_inputLock;
        std::mutex m_lock0;
        std::condition_variable m_cv0;

        ProcessingFilters *m_filters;
};

#endif /* ATG_ENGINE_SIM_ENGINE_SYNTHESIZER_H */

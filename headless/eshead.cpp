// eshead - headless Engine Simulator harness (Xan & Claude).
//
// Compiles a .mr script, runs a command file (ignition, starter, throttle,
// gears, clutch, dyno sweeps) without any window, prints measurements and
// optionally renders the audio to a 16-bit mono 44.1 kHz WAV.
//
// Usage (run with the working directory laid out like the app: ../es, ../assets):
//     eshead <main.mr> <commands.txt> [out.wav]
//
// Commands (one per line, '#' starts a comment):
//     ign 0|1             ignition off/on
//     starter 0|1         starter motor off/on
//     throttle x          target throttle 0..1
//     throttlerc s        throttle smoothing time constant (0 = app behaviour)
//     run s               simulate s seconds
//     upto rpm [max_s]    simulate until rpm >= value (default limit 10 s)
//     downto rpm [max_s]  simulate until rpm <= value
//     gear n              -1 = neutral, 0 = first gear, ...
//     clutch x            clutch pressure target 0..1
//     clutchrc s          clutch smoothing time constant
//     log 0|1             periodic status lines on/off
//     boost bar           constant boost (gauge) upstream of the throttle
//     sweep a b step settle   WOT dyno hold sweep from a to b rpm
//
// Trace columns: t, audio index, rpm, throttle, MAP kPa, intake flow, gear, km/h,
// clutch, boost bar, spool bar, charge temp C, BOV venting (0/1).
// ESDUMPIR=<path prefix> writes generated exhaust IRs to <prefix>_<i>.wav.
// Stems: ESENGVOL=0 renders the turbo layer alone, ESTURBOVOL=0 the engine alone.
// Environment: ESTRACE=1 per-frame trace, ESVOL=x synth volume, ESDBG=1 chamber debug.
// ESSIMFREQ=<Hz> overrides the engine's simulation_frequency (physics steps per second).
// ESPIPEWAV=<path prefix> collects the sound of exhausts with pipe_physics (pressure at 1 m,
// free field) at the fluid rate, resamples it to 44.1 kHz and writes <prefix>.wav and
// <prefix>.f32 (columns p_rad_1m, 0, 0, 0, Q_out: the pipesolve layout, for listener.py).
// ESFLOWDUMP=<path prefix> records the exhaust source of every physics step for an offline
// pipe solver: <prefix>.bin (float32 rows) and <prefix>.json (layout, geometry, field names).
// Note: ATG's exhaust delay filters assume 10 kHz, so with ESSIMFREQ the rendered audio has
// a shorter pipe delay; the dump itself is exact.
//
// Ported from the v0.1.11a Linux harness to master (PistonEngineSimulator) and MSVC.

#include "../include/piston_engine_simulator.h"
#include "../include/units.h"
#include "../include/pipe_solver.h"
#include "../include/pipe_network.h"
#include "../scripting/include/compiler.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

// Real-time study (ESPROF=1): wall time of the simulation steps and of audio rendering.
static double g_profSim = 0, g_profAudio = 0, g_profSimTime = 0;

namespace {

    class HarnessSimulator : public PistonEngineSimulator {
    public:
        const Afterfire &afterfire() const { return m_afterfire; }

        // Synthesizer::renderAudio() blocks until input is available; only call
        // it when it will not block (no audio thread runs in the harness).
        void renderAudioIfReady() {
            Synthesizer &s = synthesizer();
            if (s.m_inputChannelCount > 0
                && s.m_inputChannels[0].data.size() > 0
                && s.m_audioBuffer.size() < 2000
                && !s.m_processed)
            {
                s.renderAudio();
            }
        }
    };

    bool loadWav16(const std::string &path, std::vector<int16_t> &out) {
        std::ifstream f(path, std::ios::binary);
        if (!f) return false;
        char riff[12];
        f.read(riff, 12);
        while (f) {
            char id[4];
            uint32_t sz = 0;
            f.read(id, 4);
            f.read(reinterpret_cast<char *>(&sz), 4);
            if (!f) break;
            if (std::string(id, 4) == "data") {
                out.resize(sz / 2);
                f.read(reinterpret_cast<char *>(out.data()), sz);
                return true;
            }
            f.seekg(sz + (sz & 1), std::ios::cur);
        }
        return false;
    }

    void writeWav(const std::string &path, const std::vector<int16_t> &s) {
        std::ofstream f(path, std::ios::binary);
        auto w32 = [&](uint32_t v) { f.write(reinterpret_cast<char *>(&v), 4); };
        auto w16 = [&](uint16_t v) { f.write(reinterpret_cast<char *>(&v), 2); };
        f.write("RIFF", 4); w32(36 + (uint32_t)s.size() * 2); f.write("WAVE", 4);
        f.write("fmt ", 4); w32(16); w16(1); w16(1); w32(44100); w32(44100 * 2); w16(2); w16(16);
        f.write("data", 4); w32((uint32_t)s.size() * 2);
        f.write(reinterpret_cast<const char *>(s.data()), s.size() * 2);
    }

    // Exhaust source recorder for the offline pipe solver (ESFLOWDUMP).
    // One float32 row per physics step:
    //   global: t [s], rpm, throttle setting [0..1], manifold pressure [Pa]
    //   per cylinder (FieldsPerCylinder): see cylinderFields below.
    // Windowed-sinc resampler (Blackman, 48 input samples each side, cutoff 0.45 fout).
    std::vector<float> resampleSinc(const std::vector<float> &in, double fin, double fout) {
        const int L = 48;
        const double fc = 0.45 * fout / fin;   // cycles per input sample
        const size_t nOut = (size_t)(in.size() * fout / fin);
        std::vector<float> out(nOut);
        for (size_t n = 0; n < nOut; ++n) {
            const double x = n * fin / fout;
            const long long i0 = (long long)std::floor(x);
            double acc = 0;
            for (long long k = i0 - L + 1; k <= i0 + L; ++k) {
                if (k < 0 || k >= (long long)in.size()) continue;
                const double u = x - k;
                const double sinc = (std::abs(u) < 1e-12) ? 1.0 : std::sin(3.14159265358979 * 2 * fc * u) / (3.14159265358979 * 2 * fc * u);
                const double wpos = 0.5 + u / (2.0 * L);   // 0..1 across the window
                const double win = 0.42 - 0.5 * std::cos(2 * 3.14159265358979 * wpos) + 0.08 * std::cos(4 * 3.14159265358979 * wpos);
                acc += in[(size_t)k] * 2 * fc * sinc * win;
            }
            out[n] = (float)acc;
        }
        return out;
    }

    struct FlowDump {
        static constexpr int GlobalFields = 4;
        static constexpr int FieldsPerCylinder = 10;
        std::ofstream bin;
        std::vector<float> row;
        long long steps = 0;
        double dtStep = 0;
        int cylinders = 0;

        bool open(const std::string &prefix, Engine *engine, double frequency) {
            bin.open(prefix + ".bin", std::ios::binary);
            if (!bin) return false;
            cylinders = engine->getCylinderCount();
            dtStep = 1.0 / frequency;
            row.resize(GlobalFields + FieldsPerCylinder * cylinders);

            std::ofstream js(prefix + ".json");
            char buf[512];
            js << "{\n";
            std::snprintf(buf, sizeof(buf),
                "  \"engine\": \"%s\",\n  \"simulation_frequency\": %.1f,\n  \"cylinder_count\": %d,\n"
                "  \"exhaust_system_count\": %d,\n  \"row_floats\": %d,\n",
                engine->getName().c_str(), frequency, cylinders,
                engine->getExhaustSystemCount(), (int)row.size());
            js << buf;
            js << "  \"global_fields\": [\"t_s\", \"rpm\", \"throttle\", \"map_Pa\"],\n";
            js << "  \"cylinder_fields\": [\"dn_mol\", \"dm_kg\", \"T_src_K\", \"gamma_src\", \"p_cyl_Pa\", "
                  "\"T_cyl_K\", \"p_runner_Pa\", \"T_runner_K\", \"k_flow\", \"valve_lift_m\"],\n";
            js << "  \"notes\": \"dn/dm: gas through the exhaust valve during the step, positive = out of the "
                  "cylinder; src = the side it came from. Units SI.\",\n";
            js << "  \"cylinders\": [\n";
            for (int i = 0; i < cylinders; ++i) {
                CombustionChamber *ch = engine->getChamber(i);
                Piston *piston = ch->getPiston();
                CylinderHead *head = ch->getCylinderHead();
                const int ci = piston->getCylinderIndex();
                ExhaustSystem *ex = head->getExhaustSystem(ci);
                std::snprintf(buf, sizeof(buf),
                    "    {\"bank\": %d, \"index_in_bank\": %d, \"exhaust_system\": %d, \"primary_length_m\": %.5f, "
                    "\"runner_area_m2\": %.8f, \"sound_attenuation\": %.4f}%s\n",
                    piston->getCylinderBank()->getIndex(), ci, ex->getIndex(),
                    head->getHeaderPrimaryLength(ci), head->getExhaustRunnerCrossSectionArea(),
                    head->getSoundAttenuation(ci), (i + 1 < cylinders) ? "," : "");
                js << buf;
            }
            js << "  ],\n  \"exhaust_systems\": [\n";
            for (int i = 0; i < engine->getExhaustSystemCount(); ++i) {
                ExhaustSystem *ex = engine->getExhaustSystem(i);
                std::snprintf(buf, sizeof(buf),
                    "    {\"length_m\": %.4f, \"collector_area_m2\": %.8f, \"audio_volume\": %.4f}%s\n",
                    ex->getLength(), ex->getCollectorCrossSectionArea(), ex->getAudioVolume(),
                    (i + 1 < engine->getExhaustSystemCount()) ? "," : "");
                js << buf;
            }
            js << "  ]\n}\n";
            return true;
        }

        void step(Engine *engine, double throttle) {
            float *r = row.data();
            r[0] = (float)(steps * dtStep);
            r[1] = (float)engine->getRpm();
            r[2] = (float)throttle;
            r[3] = (float)engine->getManifoldPressure();
            for (int i = 0; i < cylinders; ++i) {
                CombustionChamber *ch = engine->getChamber(i);
                CylinderHead *head = ch->getCylinderHead();
                const int ci = ch->getPiston()->getCylinderIndex();
                const double dn = ch->getLastTimestepExhaustFlow();
                const GasSystem &src = (dn >= 0) ? ch->m_system : ch->m_exhaustRunnerAndPrimary;
                const double molarMass = (src.n() > 0) ? src.mass() / src.n() : 0.029;
                float *f = r + GlobalFields + FieldsPerCylinder * i;
                f[0] = (float)dn;
                f[1] = (float)(dn * molarMass);
                f[2] = (float)src.temperature();
                f[3] = (float)src.heatCapacityRatio();
                f[4] = (float)ch->m_system.pressure();
                f[5] = (float)ch->m_system.temperature();
                f[6] = (float)ch->m_exhaustRunnerAndPrimary.pressure();
                f[7] = (float)ch->m_exhaustRunnerAndPrimary.temperature();
                f[8] = (float)head->exhaustFlowRate(ci);
                f[9] = (float)head->exhaustValveLift(ci);
            }
            bin.write(reinterpret_cast<const char *>(r), row.size() * sizeof(float));
            ++steps;
        }
    };

    // Per-cycle cylinder diagnostics (ESCYLDBG=<cylinder>,<start time s>): at every ignition of
    // that cylinder, prints the gas exchange of the cycle before (mmol through the intake valve
    // in / back out, through the exhaust valve out / back in), the charge at ignition (fuel,
    // O2 and inert fractions, mol), and how the previous flame ended (burnt share, efficiency,
    // peak pressure, AFR).
    struct CylDebug {
        int cyl = 0;
        double tStart = 0, t = 0, dt = 0;
        bool lastLit = false;
        double inPos = 0, inNeg = 0, exOut = 0, exBack = 0, peakP = 0;
        double lastPct = 0, lastEff = 0, lastPeak = 0, lastAfr = 0;
        // Work [J] with both valves closed / exhaust open / intake open (overlap counts as
        // intake), mean pressures while the exhaust valve is open (cylinder, runner) and
        // while the intake valve is open (cylinder, intake runner).
        double vPrev = -1, wClosed = 0, wEx = 0, wIn = 0;
        double exPc = 0, exPr = 0, exN = 0, inPc = 0, inPr = 0, inN = 0;
        double qCyl0 = 0, qPort0 = 0;
        void step(Engine *engine) {
            t += dt;
            CombustionChamber *ch = engine->getChamber(cyl);
            const double di = ch->getLastTimestepIntakeFlow(), de = ch->getLastTimestepExhaustFlow();
            if (di > 0) inPos += di; else inNeg -= di;
            if (de > 0) exOut += de; else exBack -= de;
            peakP = std::max(peakP, ch->m_system.pressure());
            const int ci = ch->getPiston()->getCylinderIndex();
            const bool exOpen = ch->getCylinderHead()->exhaustFlowRate(ci) > 0;
            const bool inOpen = ch->getCylinderHead()->intakeFlowRate(ci) > 0;
            const double vol = ch->getVolume(), pc = ch->m_system.pressure();
            if (t >= tStart && t < tStart + 0.035) {
                std::printf("TR %.6f ang %.2f V %.4e p %.0f T %.0f lit %d frac %.3f fs %.2f in %d ex %d adv %.1f pex %.0f pin %.0f Tex %.0f Tin %.0f nin %.3e\n",
                    t, engine->getOutputCrankshaft()->getCycleAngle() * 180 / 3.14159265, vol, pc,
                    ch->m_system.temperature(), ch->m_lit ? 1 : 0,
                    ch->m_flameEvent.total_n > 0 ? ch->m_flameEvent.lit_n / ch->m_flameEvent.total_n : 0.0,
                    ch->m_flameEvent.flameSpeed, inOpen ? 1 : 0, exOpen ? 1 : 0,
                    engine->getIgnitionModule()->getTimingAdvance() * 180 / 3.14159265,
                    ch->m_exhaustRunnerAndPrimary.pressure(), ch->m_intakeRunnerAndManifold.pressure(),
                    ch->m_exhaustRunnerAndPrimary.temperature(), ch->m_intakeRunnerAndManifold.temperature(),
                    ch->m_intakeRunnerAndManifold.n());
            }
            if (vPrev >= 0) {
                const double w = pc * (vol - vPrev);
                if (inOpen) wIn += w; else if (exOpen) wEx += w; else wClosed += w;
            }
            vPrev = vol;
            if (exOpen && !inOpen) { exPc += pc; exPr += ch->m_exhaustRunnerAndPrimary.pressure(); exN += 1; }
            if (inOpen) { inPc += pc; inPr += ch->m_intakeRunnerAndManifold.pressure(); inN += 1; }
            const bool lit = ch->m_lit;
            if (!lit && lastLit) {
                lastPct = ch->m_flameEvent.percentageLit; lastEff = ch->m_flameEvent.efficiency;
                lastPeak = peakP; lastAfr = ch->lastEventAfr();
            }
            if (lit && !lastLit) {
                if (t >= tStart) {
                    const GasSystem::Mix &m = ch->m_flameEvent.globalMix;
                    const double sum = std::max(1e-12, m.p_fuel + m.p_o2 + m.p_inert);
                    std::printf("WORK t=%.4f | closed %.1f J, exhaust stroke %.1f J, intake stroke %.1f J | exhaust open: cyl %.1f runner %.1f kPa | intake open: cyl %.1f runner %.1f kPa | heat wall %.1f J port %.1f J\n",
                        t, wClosed, wEx, wIn, exPc / std::max(1.0, exN) / 1e3, exPr / std::max(1.0, exN) / 1e3,
                        inPc / std::max(1.0, inN) / 1e3, inPr / std::max(1.0, inN) / 1e3,
                        ch->m_heatLossCyl - qCyl0, ch->m_heatLossPort - qPort0);
                    std::printf("CYL t=%.4f rpm=%.0f | intake in %.3f back %.3f | exhaust out %.3f back %.3f mmol | charge fuel %.3f o2 %.3f inert %.3f n=%.3f mmol | prev flame burnt %.2f eff %.2f peak %.1f bar afr %.1f\n",
                        t, engine->getRpm(), 1000 * inPos, 1000 * inNeg, 1000 * exOut, 1000 * exBack,
                        m.p_fuel / sum, m.p_o2 / sum, m.p_inert / sum, 1000 * ch->m_system.n(),
                        lastPct, lastEff, lastPeak / 1e5, lastAfr);
                }
                inPos = inNeg = exOut = exBack = 0; peakP = 0;
                wClosed = wEx = wIn = 0; exPc = exPr = exN = inPc = inPr = inN = 0;
                qCyl0 = ch->m_heatLossCyl; qPort0 = ch->m_heatLossPort;
            }
            lastLit = lit;
        }
    };

    struct Ctx {
        HarnessSimulator *sim = nullptr;
        Engine *engine = nullptr;
        FlowDump *dump = nullptr;
        CylDebug *cyl = nullptr;
        double target = 0, setting = 0;
        double dynoSpeed = 0;  // rad/s, used when hold
        double clutchTarget = 1.0, clutch = 1.0, clutchRC = 0.001;
        double throttleRC = 0.0; // 0 = app behaviour (half-step per frame)
        std::vector<int16_t> audio;
        bool recordAudio = false;
        bool pipeTap = false;
        std::vector<float> pipeP, pipeQ;   // pipe sound at the fluid rate (summed over exhausts)
        double t = 0;
        bool log = true;
    };

    void frame(Ctx &c, double dt) {
        if (c.throttleRC <= 0) c.setting = c.target * 0.5 + 0.5 * c.setting;
        else { const double a = dt / (dt + c.throttleRC); c.setting = c.setting * (1 - a) + c.target * a; }
        {
            const double a = dt / (dt + c.clutchRC);
            c.clutch = c.clutch * (1 - a) + c.clutchTarget * a;
            c.sim->getTransmission()->setClutchPressure(c.clutch);
        }
        c.engine->setSpeedControl(c.setting);
        c.sim->m_dyno.m_rotationSpeed = c.dynoSpeed;

        const auto tA = std::chrono::steady_clock::now();
        c.sim->startFixedFrame(dt);
        while (c.sim->simulateStep()) {
            if (c.dump != nullptr) c.dump->step(c.engine, c.setting);
            if (c.cyl != nullptr) c.cyl->step(c.engine);
        }
        c.sim->endFrame();
        const auto tB = std::chrono::steady_clock::now();
        c.sim->renderAudioIfReady();
        const auto tC = std::chrono::steady_clock::now();
        g_profSim += std::chrono::duration<double>(tB - tA).count();
        g_profAudio += std::chrono::duration<double>(tC - tB).count();
        g_profSimTime += dt;

        if (c.pipeTap) {
            std::vector<float> p, q, sumP, sumQ;
            for (int i = 0; i < c.engine->getExhaustSystemCount(); ++i) {
                ExhaustSystem *ex = c.engine->getExhaustSystem(i);
                if (!ex->hasPipe()) continue;
                ex->takePipeAudio(p, q);
                if (sumP.empty()) { sumP = p; sumQ = q; }
                else for (size_t k = 0; k < std::min(p.size(), sumP.size()); ++k) { sumP[k] += p[k]; sumQ[k] += q[k]; }
            }
            c.pipeP.insert(c.pipeP.end(), sumP.begin(), sumP.end());
            c.pipeQ.insert(c.pipeQ.end(), sumQ.begin(), sumQ.end());
        }

        int16_t buf[4096];
        const int n = c.sim->readAudioOutput(4096, buf);
        if (c.recordAudio) c.audio.insert(c.audio.end(), buf, buf + n);
        c.t += dt;
    }

    // Boost state of the first turbo/supercharger, as text ("" when none).
    std::string boostStatus(const Engine *engine, bool trace) {
        if (engine->getForcedInductionCount() == 0) return trace ? " 0 0 0 0" : "";
        const ForcedInduction *fi = engine->getForcedInduction(0);
        char buf[128];
        if (trace) {
            std::snprintf(buf, sizeof(buf), " %.3f %.3f %.1f %d",
                fi->getBoost() / units::bar, fi->getSpool() / units::bar,
                fi->getChargeTemperature() - 273.15, fi->isVenting() ? 1 : 0);
        }
        else {
            std::snprintf(buf, sizeof(buf), " boost=%5.2fbar spool=%5.2f Tc=%3.0fC%s",
                fi->getBoost() / units::bar, fi->getSpool() / units::bar,
                fi->getChargeTemperature() - 273.15, fi->isVenting() ? " BOV" : "");
        }
        return buf;
    }

    void run(Ctx &c, double seconds, double logEvery = 0.25) {
        const double dt = 1.0 / 60.0;
        double nextLog = c.t;
        const double end = c.t + seconds;
        while (c.t < end - 1e-9) {
            frame(c, dt);
            if (std::getenv("ESTRACE")) {
                std::printf("TRACE %.4f %zu %.1f %.4f %.2f %.6e %d %.2f %.3f%s\n",
                    c.t, c.audio.size(), c.engine->getRpm(), c.setting,
                    c.engine->getManifoldPressure() / 1000.0, c.engine->getIntakeFlowRate(),
                    c.sim->getTransmission()->getGear(), c.sim->getVehicle()->getSpeed() * 3.6, c.clutch,
                    boostStatus(c.engine, true).c_str());
                if (std::getenv("ESAFTER")) {
                    std::printf("AFTER %.4f heat=%.2f overrun=%d pops=%d\n", c.t,
                        c.sim->afterfire().getHeat(), (int)c.sim->afterfire().isOverrun(),
                        c.sim->afterfire().getPopCount());
                }
            }
            if (c.log && c.t >= nextLog) {
                std::printf("  t=%6.2f rpm=%7.0f sc=%.3f map=%5.1fkPa afr=%5.2f dynoT=%7.1fNm%s\n", c.t,
                    c.engine->getRpm(), c.setting,
                    c.engine->getManifoldPressure() / 1000.0, c.engine->getIntakeAfr(),
                    c.sim->getFilteredDynoTorque(), boostStatus(c.engine, false).c_str());
                if (std::getenv("ESDBG")) {
                    CombustionChamber *ch = c.engine->getChamber(0);
                    const auto mx = ch->m_system.mix();
                    std::printf("     ch0 n=%.3e P=%.1fkPa T=%.0fK fuel=%.4f o2=%.4f inert=%.4f lit=%d ign=%d\n",
                        ch->m_system.n(), ch->m_system.pressure() / 1000, ch->m_system.temperature(),
                        mx.p_fuel, mx.p_o2, mx.p_inert, (int)ch->isLit(),
                        (int)c.engine->getIgnitionModule()->m_enabled);
                }
                nextLog += logEvery;
            }
        }
    }

} // namespace

int main(int argc, char **argv) {
    if (argc < 3) {
        std::fprintf(stderr, "usage: eshead main.mr commands.txt [out.wav]\n");
        return 1;
    }

    es_script::Compiler compiler;
    compiler.initialize();
    if (!compiler.compile(argv[1])) {
        std::ifstream e("error_log.log");
        std::cout << "COMPILE FAILED\n" << e.rdbuf() << std::endl;
        return 2;
    }
    const es_script::Compiler::Output out = compiler.execute();
    if (out.engine == nullptr || out.vehicle == nullptr || out.transmission == nullptr) {
        std::cout << "EXECUTE FAILED (engine/vehicle/transmission missing)\n";
        return 3;
    }
    compiler.destroy();

    Engine *engine = out.engine;
    engine->calculateDisplacement();
    std::printf("Engine: %s  displacement=%.1f cc  cylinders=%d  redline=%.0f\n",
        engine->getName().c_str(), engine->getDisplacement() * 1e6, engine->getCylinderCount(),
        units::toRpm(engine->getRedline()));

    // Same setup as Engine::createSimulator(), but with our subclass.
    HarnessSimulator sim;
    sim.initialize(out.simulatorParameters);
    sim.loadSimulation(engine, out.vehicle, out.transmission);
    sim.setFluidSimulationSteps(8);
    int simFrequency = static_cast<int>(engine->getSimulationFrequency());
    if (std::getenv("ESSIMFREQ")) {
        simFrequency = std::atoi(std::getenv("ESSIMFREQ"));
        std::printf("Simulation frequency overridden: %d Hz (engine script: %.0f Hz)\n",
            simFrequency, engine->getSimulationFrequency());
    }
    sim.setSimulationFrequency(simFrequency);

    Synthesizer::AudioParameters ap = sim.synthesizer().getAudioParameters();
    ap.inputSampleNoise = static_cast<float>(engine->getInitialJitter());
    ap.airNoise = static_cast<float>(engine->getInitialNoise());
    ap.dF_F_mix = static_cast<float>(engine->getInitialHighFrequencyGain());
    if (std::getenv("ESVOL")) ap.volume = static_cast<float>(std::atof(std::getenv("ESVOL")));
    if (std::getenv("ESENGVOL")) ap.engineVolume = static_cast<float>(std::atof(std::getenv("ESENGVOL")));
    if (std::getenv("ESTURBOVOL")) ap.turboVolume = static_cast<float>(std::atof(std::getenv("ESTURBOVOL")));
    sim.synthesizer().setAudioParameters(ap);

    for (int i = 0; i < engine->getExhaustSystemCount(); ++i) {
        ImpulseResponse *r = engine->getExhaustSystem(i)->getImpulseResponse();
        std::vector<int16_t> ir;
        if (r->isGenerated()) {
            ir = r->getSamples();
            std::printf("Exhaust %d: generated IR %s (%zu samples, volume %.4f)\n",
                i, r->getFilename().c_str(), ir.size(), r->getVolume());
            if (std::getenv("ESDUMPIR")) {
                const std::string fn = std::string(std::getenv("ESDUMPIR")) + "_" + std::to_string(i) + ".wav";
                writeWav(fn, ir);
                std::printf("  dumped to %s\n", fn.c_str());
            }
        }
        else if (!loadWav16(r->getFilename(), ir)) {
            std::printf("IR load failed: %s\n", r->getFilename().c_str());
            return 4;
        }
        sim.synthesizer().initializeImpulseResponse(ir.data(), (unsigned)ir.size(), r->getVolume(), i);
    }

    // Drain the initial silent buffer.
    {
        std::vector<int16_t> junk(50000);
        sim.readAudioOutput(50000, junk.data());
    }

    Ctx c;
    c.sim = &sim;
    c.engine = engine;
    if (argc > 3) c.recordAudio = true;

    c.pipeTap = std::getenv("ESPIPEWAV") != nullptr;
    PistonEngineSimulator::s_profOn = std::getenv("ESPROF") != nullptr;
    CylDebug cylDebug;
    if (const char *cd = std::getenv("ESCYLDBG")) {
        cylDebug.cyl = std::atoi(cd);
        if (const char *comma = std::strchr(cd, ',')) cylDebug.tStart = std::atof(comma + 1);
        cylDebug.dt = 1.0 / simFrequency;
        c.cyl = &cylDebug;
    }
    FlowDump flowDump;
    if (std::getenv("ESFLOWDUMP")) {
        if (!flowDump.open(std::getenv("ESFLOWDUMP"), engine, simFrequency)) {
            std::printf("cannot open flow dump: %s\n", std::getenv("ESFLOWDUMP"));
            return 6;
        }
        c.dump = &flowDump;
        std::printf("Flow dump: %s.bin / .json (%d floats per step)\n",
            std::getenv("ESFLOWDUMP"), (int)flowDump.row.size());
    }

    std::ifstream cmds(argv[2]);
    if (!cmds) {
        std::printf("cannot open command file: %s\n", argv[2]);
        return 5;
    }

    std::string line;
    while (std::getline(cmds, line)) {
        std::istringstream ss(line);
        std::string cmd;
        if (!(ss >> cmd) || cmd[0] == '#') continue;
        if (cmd == "ign") { int v; ss >> v; engine->getIgnitionModule()->m_enabled = (v != 0); }
        else if (cmd == "starter") { int v; ss >> v; sim.m_starterMotor.m_enabled = (v != 0); }
        else if (cmd == "throttle") { ss >> c.target; }
        else if (cmd == "log") { int v; ss >> v; c.log = (v != 0); }
        else if (cmd == "run") { double s; ss >> s; std::printf("[run %.2fs target=%.3f]\n", s, c.target); run(c, s); }
        else if (cmd == "upto" || cmd == "downto") {
            // Run until the engine reaches an rpm (or a time limit): scenarios that
            // shift at an rpm work for any engine and gearing.
            double target = 0, limit = 10;
            ss >> target >> limit;
            const double start = c.t;
            const bool up = (cmd == "upto");
            while (c.t - start < limit) {
                const double rpm = engine->getRpm();
                if (up ? (rpm >= target) : (rpm <= target)) break;
                run(c, 1.0 / 60.0);
            }
            std::printf("[%s %.0f rpm: reached %.0f rpm after %.2fs]\n",
                cmd.c_str(), target, engine->getRpm(), c.t - start);
        }
        else if (cmd == "gear") { int g; ss >> g; sim.getTransmission()->changeGear(g); }
        else if (cmd == "clutch") { ss >> c.clutchTarget; }
        else if (cmd == "clutchrc") { ss >> c.clutchRC; }
        else if (cmd == "throttlerc") { ss >> c.throttleRC; }
        else if (cmd == "boost") {
            // Constant boost [bar gauge] upstream of the throttle on every intake.
            double b; ss >> b;
            for (int i = 0; i < engine->getIntakeCount(); ++i) {
                engine->getIntake(i)->setInletPressure(
                    units::pressure(1.0, units::atm) + units::pressure(b, units::bar));
            }
        }
        else if (cmd == "sweep") {
            // WOT sweep from a to b rpm with the dyno in hold; settle seconds per point.
            double a, b, st, settle; ss >> a >> b >> st >> settle;
            const bool oldLog = c.log; c.log = false;
            sim.m_dyno.m_enabled = true; sim.m_dyno.m_hold = true;
            c.target = 1.0;
            std::printf("%7s %9s %9s %9s %8s %7s\n", "rpm", "Nm", "lbft", "hp", "PS", "bar");
            for (double r = a; r <= b + 1e-6; r += st) {
                c.dynoSpeed = units::rpm(r);
                run(c, settle);
                double tq = 0; int k = 0;
                for (int i = 0; i < 20; ++i) { run(c, 1.0 / 60.0); tq += sim.getFilteredDynoTorque(); ++k; }
                tq /= k;
                const double p = tq * units::rpm(r);
                const double boost = (engine->getForcedInductionCount() > 0)
                    ? engine->getForcedInduction(0)->getBoost() / units::bar
                    : 0.0;
                std::printf("%7.0f %9.1f %9.1f %9.1f %8.1f %7.2f   (actual %6.0f rpm)\n", r, tq, tq / 1.35582,
                    p / 745.7, p / 735.5, boost, engine->getRpm());
            }
            sim.m_dyno.m_enabled = false; sim.m_dyno.m_hold = false; c.dynoSpeed = 0;
            c.target = 0; c.log = oldLog;
        }
        else {
            std::printf("unknown command: %s\n", cmd.c_str());
        }
        std::fflush(stdout);
    }

    if (c.pipeTap && !c.pipeP.empty()) {
        const double fin = sim.getFluidSimulationFrequency();
        const std::vector<float> p = resampleSinc(c.pipeP, fin, 44100.0);
        const std::vector<float> q = resampleSinc(c.pipeQ, fin, 44100.0);
        const std::string prefix = std::getenv("ESPIPEWAV");
        {
            std::ofstream f(prefix + ".f32", std::ios::binary);
            for (size_t i = 0; i < p.size(); ++i) {
                const float v[5] = { p[i], 0, 0, 0, q[i] };
                f.write(reinterpret_cast<const char *>(v), sizeof(v));
            }
        }
        std::vector<float> a(p.size());
        for (size_t i = 0; i < p.size(); ++i) a[i] = std::abs(p[i]);
        std::vector<float> sorted = a;
        std::nth_element(sorted.begin(), sorted.begin() + (size_t)(0.999 * (sorted.size() - 1)), sorted.end());
        const double ref = std::max(1e-9f, sorted[(size_t)(0.999 * (sorted.size() - 1))]);
        std::vector<int16_t> pcm(p.size());
        for (size_t i = 0; i < p.size(); ++i) pcm[i] = (int16_t)std::lround(std::tanh(p[i] * 0.7 / ref) * 0.95 * 32767);
        writeWav(prefix + ".wav", pcm);
        long long steps = 0; int cells = 0;
        for (int i = 0; i < engine->getExhaustSystemCount(); ++i) {
            ExhaustSystem *ex = engine->getExhaustSystem(i);
            if (ex->hasNetwork()) { steps += ex->getNetwork()->getStepCount(); cells += ex->getNetwork()->getCellCount(); }
            else if (ex->hasPipe()) { steps += ex->getPipe()->getStepCount(); cells += ex->getPipe()->getCellCount(); }
        }
        std::printf("pipe sound: %s.wav (%.1f s, fluid rate %.0f Hz, %lld pipe steps, %d cells, peak/rms ref %.2f Pa)\n",
            prefix.c_str(), p.size() / 44100.0, fin, steps, cells, ref);
    }

    if (c.recordAudio) {
        writeWav(argv[3], c.audio);
        std::printf("wrote %s (%.1f s)\n", argv[3], c.audio.size() / 44100.0);
    }

    if (PistonEngineSimulator::s_profOn && g_profSimTime > 0) {
        const double *q = PistonEngineSimulator::s_prof;
        const double sec = q[0] + q[1] + q[2] + q[3] + q[4] + q[5];
        auto pc = [&](double v) { return 100.0 * v / g_profSimTime; };
        std::printf("PROF (%% of one core for real time, %.1f s simulated): total sim %.0f%%, audio render %.0f%%\n",
            g_profSimTime, pc(g_profSim), pc(g_profAudio));
        std::printf("PROF   ignition+chamber update %.1f%%, ATG volumes %.1f%%, chamber flows %.1f%%, intake pipes %.1f%%, exhaust pipes %.1f%%, synthesizer feed %.1f%%, rest (rigid body, dyno, ...) %.1f%%\n",
            pc(q[0]), pc(q[1]), pc(q[2]), pc(q[3]), pc(q[4]), pc(q[5]), pc(g_profSim - sec));
        std::printf("PROF   of which: exhaust valve->pipe coupling %.1f%%, intake port<->pipe coupling %.1f%%\n", pc(q[6]), pc(q[7]));
        std::printf("PROF   coupling internals (serial only): solve %.1f%%, move gas %.1f%%\n", pc(q[8]), pc(q[9]));
        sim.pipeWorkerReport(g_profSimTime);
        std::printf("PROF   coupling solves %lld, flow evaluations per solve %.1f\n", PistonEngineSimulator::s_profSolves,
            PistonEngineSimulator::s_profSolves > 0 ? (double)PistonEngineSimulator::s_profEvals / PistonEngineSimulator::s_profSolves : 0.0);
    }

    sim.releaseSimulation();
    return 0;
}

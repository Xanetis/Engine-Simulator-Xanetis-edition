#include "../include/piston_engine_simulator.h"

#include "../include/constants.h"
#include "../include/units.h"
#include "../include/pipe_solver.h"
#include "../include/pipe_network.h"

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <assert.h>
#include <atomic>
#include <chrono>
#include <condition_variable>
#include <limits>
#include <memory>
#include <mutex>
#include <thread>
#include <vector>
#include <immintrin.h>
#include <set>

PistonEngineSimulator::PistonEngineSimulator() {
    m_engine = nullptr;
    m_transmission = nullptr;
    m_vehicle = nullptr;
    m_delayFilters = nullptr;

    m_crankConstraints = nullptr;
    m_cylinderWallConstraints = nullptr;
    m_linkConstraints = nullptr;
    m_crankshaftFrictionConstraints = nullptr;
    m_crankshaftLinks = nullptr;

    m_exhaustFlowStagingBuffer = nullptr;

    m_derivativeFilter.m_dt = 1.0;
    m_fluidSimulationSteps = 8;
}

PistonEngineSimulator::~PistonEngineSimulator() {
    assert(m_crankConstraints == nullptr);
    assert(m_cylinderWallConstraints == nullptr);
    assert(m_linkConstraints == nullptr);
    assert(m_crankshaftFrictionConstraints == nullptr);
    assert(m_exhaustFlowStagingBuffer == nullptr);
    assert(m_delayFilters == nullptr);
    assert(m_antialiasingFilters == nullptr);
}

void PistonEngineSimulator::loadSimulation(Engine *engine, Vehicle *vehicle, Transmission *transmission) {
    Simulator::loadSimulation(engine, vehicle, transmission);

    m_engine = engine;
    m_vehicle = vehicle;
    m_transmission = transmission;

    GasSystem::setEnthalpyFlow(engine != nullptr && engine->getCylinderModel() >= 1);
    GasSystem::setRealThermo(engine != nullptr && engine->getCylinderModel() >= 1);

    const int crankCount = m_engine->getCrankshaftCount();
    const int cylinderCount = m_engine->getCylinderCount();
    const int linkCount = cylinderCount * 2;

    if (crankCount <= 0) return;

    m_crankConstraints = new atg_scs::FixedPositionConstraint[crankCount];
    m_cylinderWallConstraints = new atg_scs::LineConstraint[cylinderCount];
    m_linkConstraints = new atg_scs::LinkConstraint[linkCount];
    m_crankshaftFrictionConstraints = new atg_scs::RotationFrictionConstraint[crankCount];
    m_crankshaftLinks = new atg_scs::ClutchConstraint[crankCount - 1];
    m_delayFilters = new DelayFilter[cylinderCount];

    const double ks = 5000;
    const double kd = 10;

    for (int i = 0; i < crankCount; ++i) {
        Crankshaft *outputShaft = m_engine->getCrankshaft(0);
        Crankshaft *crankshaft = m_engine->getCrankshaft(i);

        m_crankConstraints[i].setBody(&crankshaft->m_body);
        m_crankConstraints[i].setWorldPosition(
            crankshaft->getPosX(),
            crankshaft->getPosY());
        m_crankConstraints[i].setLocalPosition(0.0, 0.0);
        m_crankConstraints[i].m_kd = kd;
        m_crankConstraints[i].m_ks = ks;

        crankshaft->m_body.p_x = crankshaft->getPosX();
        crankshaft->m_body.p_y = crankshaft->getPosY();
        crankshaft->m_body.theta = 0;
        crankshaft->m_body.m =
            crankshaft->getMass() + crankshaft->getFlywheelMass();
        crankshaft->m_body.I = crankshaft->getMomentOfInertia();

        m_crankshaftFrictionConstraints[i].m_minTorque = -crankshaft->getFrictionTorque();
        m_crankshaftFrictionConstraints[i].m_maxTorque = crankshaft->getFrictionTorque();
        m_crankshaftFrictionConstraints[i].setBody(&m_engine->getCrankshaft(i)->m_body);

        m_system->addRigidBody(&m_engine->getCrankshaft(i)->m_body);
        m_system->addConstraint(&m_crankConstraints[i]);
        m_system->addConstraint(&m_crankshaftFrictionConstraints[i]);

        if (crankshaft != outputShaft) {
            atg_scs::ClutchConstraint *crankLink = &m_crankshaftLinks[i - 1];
            crankLink->setBody1(&outputShaft->m_body);
            crankLink->setBody2(&crankshaft->m_body);

            m_system->addConstraint(crankLink);
        }
    }

    m_transmission->addToSystem(m_system, &m_vehicleMass, m_vehicle, m_engine);
    m_vehicle->addToSystem(m_system, &m_vehicleMass);

    m_vehicleDrag.initialize(&m_vehicleMass, m_vehicle);
    m_system->addConstraint(&m_vehicleDrag);

    m_vehicleMass.reset();
    m_vehicleMass.m = 1.0;
    m_vehicleMass.I = 1.0;
    m_system->addRigidBody(&m_vehicleMass);

    for (int i = 0; i < cylinderCount; ++i) {
        Piston *piston = m_engine->getPiston(i);
        ConnectingRod *connectingRod = piston->getRod();

        CylinderBank *bank = piston->getCylinderBank();
        const double dx = std::cos(bank->getAngle() + constants::pi / 2);
        const double dy = std::sin(bank->getAngle() + constants::pi / 2);

        m_cylinderWallConstraints[i].setBody(&piston->m_body);
        m_cylinderWallConstraints[i].m_dx = dx;
        m_cylinderWallConstraints[i].m_dy = dy;
        m_cylinderWallConstraints[i].m_local_x = 0.0;
        m_cylinderWallConstraints[i].m_local_y = piston->getWristPinLocation();
        m_cylinderWallConstraints[i].m_p0_x = bank->getX();
        m_cylinderWallConstraints[i].m_p0_y = bank->getY();
        m_cylinderWallConstraints[i].m_ks = ks;
        m_cylinderWallConstraints[i].m_kd = kd;

        piston->setCylinderConstraint(&m_cylinderWallConstraints[i]);

        m_linkConstraints[i * 2 + 0].setBody1(&connectingRod->m_body);
        m_linkConstraints[i * 2 + 0].setBody2(&piston->m_body);
        m_linkConstraints[i * 2 + 0]
            .setLocalPosition1(0.0, connectingRod->getLittleEndLocal());
        m_linkConstraints[i * 2 + 0].setLocalPosition2(0.0, piston->getWristPinLocation());
        m_linkConstraints[i * 2 + 0].m_ks = ks;
        m_linkConstraints[i * 2 + 0].m_kd = kd;

        double journal_x = 0.0, journal_y = 0.0;
        if (connectingRod->getMasterRod() == nullptr) {
            Crankshaft *crankshaft = connectingRod->getCrankshaft();
            crankshaft->getRodJournalPositionLocal(
                connectingRod->getJournal(),
                &journal_x,
                &journal_y);
            m_linkConstraints[i * 2 + 1].setBody2(&crankshaft->m_body);
        }
        else {
            connectingRod->getMasterRod()->getRodJournalPositionLocal(
                connectingRod->getJournal(),
                &journal_x,
                &journal_y);
            m_linkConstraints[i * 2 + 1].setBody2(&connectingRod->getMasterRod()->m_body);
        }

        m_linkConstraints[i * 2 + 1].setBody1(&connectingRod->m_body);
        m_linkConstraints[i * 2 + 1]
            .setLocalPosition1(0.0, connectingRod->getBigEndLocal());
        m_linkConstraints[i * 2 + 1]
            .setLocalPosition2(journal_x, journal_y);
        m_linkConstraints[i * 2 + 1].m_ks = ks;
        m_linkConstraints[i * 2 + 0].m_kd = kd;

        piston->m_body.m = piston->getMass();
        piston->m_body.I = 1.0;

        connectingRod->m_body.m = connectingRod->getMass();
        connectingRod->m_body.I = connectingRod->getMomentOfInertia();

        m_system->addRigidBody(&piston->m_body);
        m_system->addRigidBody(&connectingRod->m_body);
        m_system->addConstraint(&m_linkConstraints[i * 2 + 0]);
        m_system->addConstraint(&m_linkConstraints[i * 2 + 1]);
        m_system->addConstraint(&m_cylinderWallConstraints[i]);
        m_system->addForceGenerator(m_engine->getChamber(i));
    }

    m_dyno.connectCrankshaft(m_engine->getOutputCrankshaft());
    m_system->addConstraint(&m_dyno);

    m_starterMotor.connectCrankshaft(m_engine->getOutputCrankshaft());
    m_starterMotor.m_maxTorque = m_engine->getStarterTorque();
    m_starterMotor.m_rotationSpeed = -m_engine->getStarterSpeed();
    m_system->addConstraint(&m_starterMotor);

    placeAndInitialize();
    initializeSynthesizer();

    m_cylinderSubsteps = 1;
    if (const char *k = std::getenv("ESCYLSUB")) {
        const int v = std::atoi(k);
        if (v > 1 && m_fluidSimulationSteps % v == 0) m_cylinderSubsteps = v;
    }
}

double PistonEngineSimulator::getAverageOutputSignal() const {
    double sum = 0.0;
    for (int i = 0; i < m_engine->getExhaustSystemCount(); ++i) {
        sum += m_engine->getExhaustSystem(i)->getSystem()->pressure();
    }

    return sum / m_engine->getExhaustSystemCount();
}

void PistonEngineSimulator::placeAndInitialize() {
    const int cylinderCount = m_engine->getCylinderCount();
    for (int i = 0; i < cylinderCount; ++i) {
        ConnectingRod *rod = m_engine->getConnectingRod(i);

        if (rod->getRodJournalCount() != 0) {
            placeCylinder(i);
        }
    }

    for (int i = 0; i < cylinderCount; ++i) {
        placeCylinder(i);
    }

    for (int i = 0; i < cylinderCount; ++i) {
        m_engine->getChamber(i)->m_system.initialize(
            units::pressure(1.0, units::atm),
            m_engine->getChamber(i)->getVolume(),
            units::celcius(25.0)
        );

        Piston *piston = m_engine->getChamber(i)->getPiston();
        CylinderHead *head = m_engine->getChamber(i)->getCylinderHead();
        ExhaustSystem *exhaust = head->getExhaustSystem(piston->getCylinderIndex());
        const double exhaustLength =
            head->getHeaderPrimaryLength(piston->getCylinderIndex())
            + exhaust->getLength();
        const double speedOfSound = 343.0 * units::m / units::sec;
        const double delay = exhaustLength / speedOfSound;
        m_delayFilters[i].initialize(delay, 10000.0);
    }

    m_engine->getIgnitionModule()->reset();

    m_exhaustFlowStagingBuffer = new double[
        m_engine->getExhaustSystemCount() + 1 + TurboSound::ControlCount];

    // Overrun pops/crackles (Xan & Claude), only if some exhaust asks for them.
    m_afterfire.initialize(m_engine->getCylinderCount());
    m_afterfireEnabled = false;
    m_pipeCount = 0;
    for (int i = 0; i < m_engine->getExhaustSystemCount(); ++i) {
        if (m_engine->getExhaustSystem(i)->getAfterfire() > 0) m_afterfireEnabled = true;
        if (m_engine->getExhaustSystem(i)->hasPipe()) ++m_pipeCount;
    }

    // Pipe networks (Xan & Claude): a primary pipe per cylinder for layouts 1 (N-1) and 2 (N-N),
    // NA engines only for now. The primary is the header tube (primary_tube_length + the
    // cylinder's primary_length); with feedback (pipe_physics 2) the lumped runner keeps only
    // the port volume (the tube is now the pipe).
    for (int e = 0; e < m_engine->getExhaustSystemCount(); ++e) {
        ExhaustSystem *exhaust = m_engine->getExhaustSystem(e);
        if (!exhaust->hasPipe() || exhaust->getPipeLayout() <= 0 || exhaust->getForcedInduction() != nullptr) continue;
        std::vector<ExhaustSystem::CylinderLink> links;
        for (int j = 0; j < m_engine->getCylinderCount(); ++j) {
            CombustionChamber *chamber = m_engine->getChamber(j);
            CylinderHead *head = chamber->getCylinderHead();
            const int ci = chamber->getPiston()->getCylinderIndex();
            if (head->getExhaustSystem(ci) != exhaust) continue;
            const double area = head->getExhaustRunnerCrossSectionArea();
            links.push_back({ j, exhaust->getPrimaryTubeLength() + head->getHeaderPrimaryLength(ci), area });
            if (exhaust->pipeFeedback()) {
                const double v = std::max(1e-6, head->getExhaustRunnerVolume());
                chamber->m_exhaustRunnerAndPrimary.initialize(units::pressure(1.0, units::atm), v, units::celcius(25.0));
                chamber->m_exhaustRunnerAndPrimary.setGeometry(v / area, std::sqrt(area), 1.0, 0.0);
            }
        }
        exhaust->buildPipeNetwork(links);
    }

    // Realistic cylinder model (Xan & Claude): start primed, i.e. intake and cylinders hold the
    // carburetted mixture, as after a pump of the throttle or with the choke. ATG starts them
    // filled with inert gas, which takes seconds of cranking to purge; with pure air instead, a big
    // plenum (Hemi, 3 L) still stays too lean to ignite (lambda > 1.9) for ~3 s at cranking flow.
    if (m_engine->getCylinderModel() >= 1) {
        for (int j = 0; j < m_engine->getCylinderCount(); ++j) {
            CombustionChamber *chamber = m_engine->getChamber(j);
            Intake *intake = chamber->getCylinderHead()->getIntake(chamber->getPiston()->getCylinderIndex());
            const GasSystem::Mix mix = intake->carburettedMix();
            chamber->m_intakeRunnerAndManifold.reset(
                chamber->m_intakeRunnerAndManifold.pressure(), units::celcius(25.0), mix);
            chamber->m_system.reset(chamber->m_system.pressure(), units::celcius(25.0), mix);
        }
        for (int k = 0; k < m_engine->getIntakeCount(); ++k) {
            Intake *intake = m_engine->getIntake(k);
            intake->m_system.reset(intake->m_system.pressure(), units::celcius(25.0), intake->carburettedMix());
        }
    }

    // Intake runners as 1D pipes (Xan & Claude, D2): realistic cylinder model only. The pipe
    // runs from the plenum (open end) to the head port; the lumped runner keeps the port volume.
    if (m_engine->getCylinderModel() >= 1) {
        for (int k = 0; k < m_engine->getIntakeCount(); ++k) {
            Intake *intake = m_engine->getIntake(k);
            if (!intake->wantsRunnerPipes()) continue;
            for (int j = 0; j < m_engine->getCylinderCount(); ++j) {
                CombustionChamber *chamber = m_engine->getChamber(j);
                CylinderHead *head = chamber->getCylinderHead();
                if (head->getIntake(chamber->getPiston()->getCylinderIndex()) != intake) continue;
                intake->buildRunnerPipe(j, intake->getRunnerLength(), head->getIntakeRunnerCrossSectionArea());
            }
        }
    }

    startPipeWorkers();
}

void PistonEngineSimulator::placeCylinder(int i) {
    ConnectingRod *rod = m_engine->getConnectingRod(i);
    Piston *piston = m_engine->getPiston(i);
    CylinderBank *bank = piston->getCylinderBank();

    double p_x, p_y;
    if (rod->getMasterRod() != nullptr) {
        rod->getMasterRod()->getRodJournalPositionGlobal(rod->getJournal(), &p_x, &p_y);
    }
    else {
        rod->getCrankshaft()->getRodJournalPositionGlobal(rod->getJournal(), &p_x, &p_y);
    }

    // (bank->m_x + bank->m_dx * s - p_x)^2 + (bank->m_y + bank->m_dy * s - p_y)^2 = (rod->m_length)^2
    const double a = bank->getDx() * bank->getDx() + bank->getDy() * bank->getDy();
    const double b = -2 * bank->getDx() * (p_x - bank->getX()) - 2 * bank->getDy() * (p_y - bank->getY());
    const double c =
        (p_x - bank->getX()) * (p_x - bank->getX())
        + (p_y - bank->getY()) * (p_y - bank->getY())
        - rod->getLength() * rod->getLength();

    const double det = b * b - 4 * a * c;
    if (det < 0) return;

    const double sqrt_det = std::sqrt(det);
    const double s0 = (-b + sqrt_det) / (2 * a);
    const double s1 = (-b - sqrt_det) / (2 * a);

    const double s = std::max(s0, s1);
    if (s < 0) return;

    const double e_x = s * bank->getDx() + bank->getX();
    const double e_y = s * bank->getDy() + bank->getY();

    const double theta = ((e_y - p_y) > 0)
        ? std::acos((e_x - p_x) / rod->getLength())
        : 2 * constants::pi - std::acos((e_x - p_x) / rod->getLength());
    rod->m_body.theta = theta - constants::pi / 2;

    double cl_x, cl_y;
    rod->m_body.localToWorld(0, rod->getBigEndLocal(), &cl_x, &cl_y);
    rod->m_body.p_x += p_x - cl_x;
    rod->m_body.p_y += p_y - cl_y;

    piston->m_body.p_x = e_x;
    piston->m_body.p_y = e_y;
    piston->m_body.theta = bank->getAngle() + constants::pi;
}

bool PistonEngineSimulator::s_profOn = false;
long long PistonEngineSimulator::s_profSolves = 0, PistonEngineSimulator::s_profEvals = 0;
double PistonEngineSimulator::s_prof[10] = { 0 };

namespace {
    thread_local bool t_pipeWorker = false;   // profiling counters are main-thread only

    // ESPIPEDBG read once (getenv scans the environment; it was called per cylinder per fluid step).
    const char *pipeDebugEnv() {
        static const char *s_env = std::getenv("ESPIPEDBG");
        return s_env;
    }

    using ProfClock = std::chrono::steady_clock;
    inline ProfClock::time_point profNow() {
        return (PistonEngineSimulator::s_profOn && !t_pipeWorker) ? ProfClock::now() : ProfClock::time_point();
    }
    inline void profAdd(int i, ProfClock::time_point &t0) {
        if (!PistonEngineSimulator::s_profOn || t_pipeWorker) return;
        const ProfClock::time_point t1 = ProfClock::now();
        PistonEngineSimulator::s_prof[i] += std::chrono::duration<double>(t1 - t0).count();
        t0 = t1;
    }
}

// Worker threads for the pipe tasks (Xan & Claude, 2d R5). Each worker owns some tasks; per fluid
// step it runs their coupling phase (the main thread waits for it), then their pipe phase (the
// main thread meanwhile does the next step's valve flows). Waiting: spin with pause, then yield,
// then sleep on a condition variable, so idle workers do not burn cores between frames.
class PipeWorkers {
    public:
        PipeWorkers(PistonEngineSimulator *sim, int threads) : m_sim(sim) {
            const int tasks = sim->pipeTaskCount();
            const int n = std::max(1, std::min(threads, tasks));
            m_tasks.resize(n);
            for (int t = 0; t < tasks; ++t) m_tasks[t % n].push_back(t);
            m_hasIntake.assign(n, false);
            for (int k = 0; k < n; ++k) for (int t : m_tasks[k]) if (sim->pipeTaskIsIntake(t)) m_hasIntake[k] = true;
            m_state.reset(new State[n]);
            m_lastEnd.resize(n);
            for (int k = 0; k < n; ++k) m_threads.emplace_back(&PipeWorkers::run, this, k);
        }

        ~PipeWorkers() {
            {
                std::lock_guard<std::mutex> lock(m_mutex);
                m_quit.store(true);
            }
            m_cv.notify_all();
            for (std::thread &t : m_threads) t.join();
        }

        void launch(double dt) {
            m_dt = dt;
            m_step.store(m_step.load(std::memory_order_relaxed) + 1);
            if (m_sleepers.load() > 0) {
                std::lock_guard<std::mutex> lock(m_mutex);
                m_cv.notify_all();
            }
        }

        void waitCoupled() const { waitAll(&State::coupled); }
        void waitDone() const { waitAll(&State::done); }
        // Pipe step done on the workers that own intake runner tasks (their results go into the
        // plenum on the main thread before the next coupling).
        void waitIntakeDone() const {
            const long long s = m_step.load(std::memory_order_relaxed);
            for (size_t k = 0; k < m_threads.size(); ++k) {
                if (!m_hasIntake[k]) continue;
                while (m_state[k].done.load(std::memory_order_acquire) < s) _mm_pause();
            }
        }
        int threadCount() const { return (int)m_threads.size(); }

    private:
        struct alignas(64) State {
            std::atomic<long long> coupled{ 0 };
            std::atomic<long long> done{ 0 };
            double tCouple = 0, tAdvance = 0, tWait = 0;   // [s], ESPROF
        };

    public:
        void report(double simTime) const {
            for (size_t k = 0; k < m_threads.size(); ++k) {
                std::printf("PROF   worker %zu (%zu tasks): coupling %.1f%%, pipe step %.1f%%, waiting %.1f%%\n", k, m_tasks[k].size(),
                    100 * m_state[k].tCouple / simTime, 100 * m_state[k].tAdvance / simTime, 100 * m_state[k].tWait / simTime);
            }
        }

    private:

        void waitAll(std::atomic<long long> State::*field) const {
            const long long s = m_step.load(std::memory_order_relaxed);
            for (size_t k = 0; k < m_threads.size(); ++k) {
                const std::atomic<long long> &a = m_state[k].*field;
                while (a.load(std::memory_order_acquire) < s) _mm_pause();
            }
        }

        void run(int k) {
            t_pipeWorker = true;
            long long mine = 0;
            for (;;) {
                int spins = 0;
                while (m_step.load(std::memory_order_acquire) <= mine && !m_quit.load(std::memory_order_relaxed)) {
                    if (++spins < 4000) _mm_pause();
                    else if (spins < 20000) std::this_thread::yield();
                    else {
                        std::unique_lock<std::mutex> lock(m_mutex);
                        ++m_sleepers;
                        m_cv.wait(lock, [&] { return m_step.load() > mine || m_quit.load(); });
                        --m_sleepers;
                        spins = 0;
                    }
                }
                if (m_quit.load()) return;
                ++mine;
                const double dt = m_dt;
                const bool prof = PistonEngineSimulator::s_profOn;
                const auto t0 = prof ? std::chrono::steady_clock::now() : std::chrono::steady_clock::time_point();
                for (int t : m_tasks[k]) m_sim->pipeCouple(t, dt);
                m_state[k].coupled.store(mine, std::memory_order_release);
                const auto t1 = prof ? std::chrono::steady_clock::now() : t0;
                for (int t : m_tasks[k]) m_sim->pipeAdvance(t, dt);
                m_state[k].done.store(mine, std::memory_order_release);
                if (prof) {
                    const auto t2 = std::chrono::steady_clock::now();
                    m_state[k].tCouple += std::chrono::duration<double>(t1 - t0).count();
                    m_state[k].tAdvance += std::chrono::duration<double>(t2 - t1).count();
                    if (m_lastEnd[k].time_since_epoch().count() != 0) m_state[k].tWait += std::chrono::duration<double>(t0 - m_lastEnd[k]).count();
                    m_lastEnd[k] = t2;
                }
            }
        }

        PistonEngineSimulator *m_sim;
        std::vector<std::vector<int>> m_tasks;
        std::vector<bool> m_hasIntake;
        std::unique_ptr<State[]> m_state;
        std::vector<std::chrono::steady_clock::time_point> m_lastEnd;
        std::vector<std::thread> m_threads;
        std::atomic<long long> m_step{ 0 };
        std::atomic<bool> m_quit{ false };
        std::atomic<int> m_sleepers{ 0 };
        double m_dt = 0;
        std::mutex m_mutex;
        std::condition_variable m_cv;
};

void PistonEngineSimulator::startPipeWorkers() {
    // Pipe tasks and their worker threads (Xan & Claude, 2d R5). ESPIPETHREADS=<n> sets the
    // number of workers (0 = none: the same phases run on the main thread, same results).
    stopPipeWorkers();
    m_pipeTasks.clear();
    for (int e = 0; e < m_engine->getExhaustSystemCount(); ++e) {
        if (m_engine->getExhaustSystem(e)->hasPipe()) m_pipeTasks.push_back({ m_engine->getExhaustSystem(e), nullptr });
    }
    // Intake runner pipes in groups of up to 4 cylinders (independent once the plenum exchange
    // is done on the main thread).
    for (int k = 0; k < m_engine->getIntakeCount(); ++k) {
        Intake *intake = m_engine->getIntake(k);
        if (!intake->hasRunnerPipes()) continue;
        std::vector<int> js;
        for (int j = 0; j < m_engine->getCylinderCount(); ++j) if (intake->getRunnerPipe(j) != nullptr) js.push_back(j);
        const int groups = ((int)js.size() + 3) / 4;
        for (int g = 0; g < groups; ++g) {
            const int a = (int)js.size() * g / groups, b = (int)js.size() * (g + 1) / groups;
            m_pipeTasks.push_back({ nullptr, intake, js[a], js[b - 1] + 1 });
        }
    }
    if (!m_pipeTasks.empty()) {
        const int hw = (int)std::thread::hardware_concurrency();
        int threads = std::min((int)m_pipeTasks.size(), std::max(0, hw - 1));
        if (const char *env = std::getenv("ESPIPETHREADS")) threads = std::max(0, std::atoi(env));
        if (threads > 0) m_pipeWorkers = new PipeWorkers(this, threads);
    }
}

void PistonEngineSimulator::stopPipeWorkers() {
    delete m_pipeWorkers;
    m_pipeWorkers = nullptr;
}

void PistonEngineSimulator::pipeWorkerReport(double simTime) const {
    if (m_pipeWorkers != nullptr) m_pipeWorkers->report(simTime);
}

int PistonEngineSimulator::pipeThreadCount() const {
    return (m_pipeWorkers != nullptr) ? m_pipeWorkers->threadCount() : 0;
}

void PistonEngineSimulator::simulateStep_() {
    ProfClock::time_point prof = profNow();
    const double timestep = getTimestep();
    IgnitionModule *im = m_engine->getIgnitionModule();
    im->update(timestep);

    const int cylinderCount = m_engine->getCylinderCount();
    for (int i = 0; i < cylinderCount; ++i) {
        if (im->getIgnitionEvent(i)) {
            m_engine->getChamber(i)->ignite();
        }

        m_engine->getChamber(i)->update(timestep);
    }

    for (int i = 0; i < cylinderCount; ++i) {
        m_engine->getChamber(i)->resetLastTimestepExhaustFlow();
        m_engine->getChamber(i)->resetLastTimestepIntakeFlow();
    }
    profAdd(0, prof);

    m_engine->updateForcedInduction(timestep);

    const int exhaustSystemCount = m_engine->getExhaustSystemCount();
    const int intakeCount = m_engine->getIntakeCount();
    const double fluidTimestep = timestep / m_fluidSimulationSteps;

    if (m_pipeCount > 0) {
        // Overrun detector for the pipe turbulence (Xan & Claude): closed throttle and falling
        // rpm; smoothed (~50 ms) so it fades in and out.
        const double rpm = m_engine->getRpm();
        const double rate = (rpm - m_pipeLastRpm) / timestep;
        m_pipeLastRpm = rpm;
        m_pipeRpmRate += (timestep / (0.05 + timestep)) * (rate - m_pipeRpmRate);
        // Closed throttle from the throttle itself (intake vacuum differs a lot between engines:
        // a carburetted twin idles at ~75 kPa, a turbo four holds pressure after a lift).
        // (Engine::getThrottle() is the plate closure, 1 = shut: use the pedal, 0 = released.)
        const double pedal = m_engine->getSpeedControl();
        const double sMap = std::max(0.0, std::min(1.0, (0.08 - pedal) / 0.05));
        const double sFall = std::max(0.0, std::min(1.0, (-m_pipeRpmRate - 30.0) / 170.0));   // full from -200 rpm/s
        m_pipeOverrun += (timestep / (0.05 + timestep)) * (sMap * sFall - m_pipeOverrun);
        for (int j = 0; j < exhaustSystemCount; ++j) m_engine->getExhaustSystem(j)->setPipeTurbulenceScale(m_pipeOverrun);
    }
    for (int i = 0; i < m_fluidSimulationSteps; ++i) {
        for (int j = 0; j < exhaustSystemCount; ++j) {
            m_engine->getExhaustSystem(j)->process(fluidTimestep);
        }

        for (int j = 0; j < intakeCount; ++j) {
            m_engine->getIntake(j)->process(fluidTimestep);
            m_engine->getIntake(j)->m_flowRate += m_engine->getIntake(j)->m_flow;
        }
        profAdd(1, prof);

        // Experiment (ESCYLSUB=k): valve flows only every k-th fluid step, with k times the step.
        if ((i + 1) % m_cylinderSubsteps == 0) {
            for (int j = 0; j < cylinderCount; ++j) {
                m_engine->getChamber(j)->flow(fluidTimestep * m_cylinderSubsteps);
            }
        }
        profAdd(2, prof);

        // Pipe gas dynamics (Xan & Claude): exhaust pipes and intake runner pipes as tasks.
        // With worker threads the pipe phase of this step overlaps the next step's valve flows;
        // without them the same two phases run here in the same order (identical results).
        if (m_pipeWorkers != nullptr) m_pipeWorkers->waitIntakeDone();
        for (int j = 0; j < intakeCount; ++j) {
            Intake *intake = m_engine->getIntake(j);
            if (intake->hasRunnerPipes()) settleIntakePlenum(intake);
        }
        if (m_pipeWorkers != nullptr) {
            m_pipeWorkers->launch(fluidTimestep);
            m_pipeWorkers->waitCoupled();
            profAdd(4, prof);
        }
        else if (!m_pipeTasks.empty()) {
            for (int t = 0; t < (int)m_pipeTasks.size(); ++t) {
                pipeCouple(t, fluidTimestep);
                profAdd(m_pipeTasks[t].intake != nullptr ? 3 : 4, prof);
            }
            for (int t = 0; t < (int)m_pipeTasks.size(); ++t) {
                pipeAdvance(t, fluidTimestep);
                profAdd(m_pipeTasks[t].intake != nullptr ? 3 : 4, prof);
            }
        }
    }
    // (No drain here: the last pipe step keeps running on the workers while the main thread
    // does the rigid-body step, ignition and the next step's valve flows. endFrame() drains.)

    im->resetIgnitionEvents();
}

void PistonEngineSimulator::pipeCouple(int task, double dt) {
    const PipeTask &t = m_pipeTasks[task];
    if (t.intake != nullptr) { coupleIntakeRunners(t.intake, dt, t.j0, t.j1); return; }
    ExhaustSystem *exhaust = t.exhaust;
    exhaust->latchPipeTurbulenceScale();
    if (exhaust->pipeFeedback()) { couplePipeRunners(exhaust, dt); return; }
    // pipe_physics 1: the pipe gets the gas that went through its cylinders' exhaust valves.
    for (int j = 0; j < m_engine->getCylinderCount(); ++j) {
        CombustionChamber *chamber = m_engine->getChamber(j);
        if (chamber->getCylinderHead()->getExhaustSystem(chamber->getPiston()->getCylinderIndex()) != exhaust) continue;
        const double dn = chamber->getLastIterationExhaustFlow();
        const GasSystem &src = (dn >= 0) ? chamber->m_system : chamber->m_exhaustRunnerAndPrimary;
        const double molarMass = (src.n() > 0) ? src.mass() / src.n() : 0.029;
        if (exhaust->hasNetwork()) exhaust->pipeInjectTo(exhaust->pipeInletFor(j), dn * molarMass, src.temperature());
        else exhaust->pipeInject(dn * molarMass, src.temperature());
    }
}

void PistonEngineSimulator::pipeAdvance(int task, double dt) {
    const PipeTask &t = m_pipeTasks[task];
    if (t.intake != nullptr) advanceIntakeRunners(t.intake, dt, t.j0, t.j1);
    else t.exhaust->pipeStep(dt);
}

namespace {
    // Implicit flow from several gas volumes into one sink (Xan & Claude). The sink pressure
    // responds to the total inflow m as p(m) = p0 + Z (m - mRef); the orifice law is a square
    // root near equal pressures, so the root of flow(p(m)) = m is bracketed and refined with
    // Illinois (Newton with a numerical derivative did not converge and the loop blew up).
    // The gas is then moved with GasSystem::flow against a large reservoir at the solved
    // pressure; onMoved(i, dn) receives the moles moved from source i (+ = into the sink).
    struct FlowSource { GasSystem *gas; double P, T, hcr, chokeLimit, chokeRate, area, k; };

    template <typename OnMoved>
    double solveFlowsInto(
        FlowSource *src, int n, double p0, double Z, double mRef, double sinkT,
        double sinkArea, double dt, double &pSolved, OnMoved onMoved,
        const GasSystem::Mix *sinkMix = nullptr)
    {
        const double M = units::AirMolecularMass;
        const bool count = PistonEngineSimulator::s_profOn && !t_pipeWorker;
        ProfClock::time_point psolve = profNow();
        // Total mass flow into the sink at sink pressure p and its derivative d/dp (orifice law of
        // GasSystem::flowRate, both directions, choked or not; the derivative reuses its power).
        const double R = constants::R;
        auto flowD = [&](double p, double &dFdp) {
            double sum = 0, dsum = 0;
            for (int i = 0; i < n; ++i) {
                const FlowSource &r = src[i];
                if (r.k == 0) continue;
                const double g = r.hcr, cst = std::sqrt(2 * g / (g - 1));
                if (r.P > p) {                                  // source upstream
                    const double ratio = p / r.P, kT = r.k / std::sqrt(R * r.T);
                    if (ratio <= r.chokeLimit) { sum += kT * r.chokeRate * r.P; continue; }
                    const double s = std::pow(ratio, 1 / g), phi = std::fmax(s * (s - ratio), 0.0), rp = std::sqrt(phi);
                    sum += kT * r.P * cst * rp;
                    if (rp > 0) dsum += kT * cst * ((2 / g) * s * s / ratio - (1 + 1 / g) * s) / (2 * rp);
                }
                else {                                          // sink upstream: flow back into the source
                    const double ratio = r.P / p, kT = r.k / std::sqrt(R * sinkT);
                    if (ratio <= r.chokeLimit) { sum -= kT * r.chokeRate * p; dsum -= kT * r.chokeRate; continue; }
                    const double s = std::pow(ratio, 1 / g), phi = std::fmax(s * (s - ratio), 0.0), rp = std::sqrt(phi);
                    sum -= kT * p * cst * rp;
                    if (rp > 0) dsum -= kT * cst * (rp - ratio * ((2 / g) * s * s / ratio - (1 + 1 / g) * s) / (2 * rp));
                }
            }
            dFdp = dsum * M;
            return sum * M;
        };
        // g(m) = F(p0 + Z (m - mRef)) - m is strictly decreasing (dF/dp <= 0, slope <= -1). The
        // orifice law is a square root near equal pressures, where Newton overshoots and crawls,
        // so the derivative is used only for the first step (a bracket around the root, slightly
        // overshot), then Illinois as before.
        auto g = [&](double mm, double &dg) {
            if (count) ++PistonEngineSimulator::s_profEvals;
            const double pr = p0 + Z * (mm - mRef);
            const double p = std::max(1000.0, pr);
            double dF;
            const double F = flowD(p, dF);
            dg = ((pr > 1000.0) ? dF * Z : 0.0) - 1.0;
            return F - mm;
        };
        // Tolerance on the mass flow: the gas is then moved with the exact orifice law at the solved
        // pressure, so this only sets how well the pipe-end pressure matches (1e-6 kg/s over a
        // fluid step is ~1e-11 kg).
        static const double tolA = std::getenv("ESCOUPLETOL") ? std::atof(std::getenv("ESCOUPLETOL")) : 1e-6;
        const double tolR = tolA * 100;
        if (count) ++PistonEngineSimulator::s_profSolves;
        double dga, dgb;
        double a = mRef, ga = g(a, dga);
        double m = a;
        if (std::abs(ga) >= tolA + tolR * std::abs(a)) {
            double step = std::max(1e-6, 1.25 * std::abs(ga / std::fmin(dga, -1.0)));
            double b = a + ((ga > 0) ? step : -step), gb = g(b, dgb);
            for (int it = 0; it < 40 && (ga > 0) == (gb > 0); ++it) {
                a = b; ga = gb;
                step *= 2;
                b = a + ((ga > 0) ? step : -step);
                gb = g(b, dgb);
            }
            m = b;
            if (std::abs(gb) >= tolA + tolR * std::abs(b)) {
                int side = 0;
                double dgm;
                for (int it = 0; it < 30; ++it) {
                    m = (a * gb - b * ga) / (gb - ga);
                    const double gm = g(m, dgm);
                    if (std::abs(gm) < tolA + tolR * std::abs(m)) break;
                    if ((gm > 0) == (ga > 0)) { a = m; ga = gm; if (side == -1) gb *= 0.5; side = -1; }
                    else { b = m; gb = gm; if (side == 1) ga *= 0.5; side = 1; }
                }
            }
        }
        pSolved = std::max(1000.0, p0 + Z * (m - mRef));
        profAdd(8, psolve);

        GasSystem::Mix exhaustMix;
        exhaustMix.p_fuel = 0;
        exhaustMix.p_inert = 1.0;
        exhaustMix.p_o2 = 0.0;
        // A large reservoir at the solved pressure; built once per thread, then only reset
        // (initialize() recomputes the choked-flow constants with pow).
        thread_local GasSystem sink;
        thread_local bool sinkReady = false;
        if (!sinkReady) {
            sink.initialize(pSolved, units::volume(1000.0, units::m3), sinkT, exhaustMix);
            sink.setGeometry(units::distance(10.0, units::m), units::distance(10.0, units::m), 1.0, 0.0);
            sinkReady = true;
        }
        sink.reset(pSolved, sinkT, (sinkMix != nullptr) ? *sinkMix : exhaustMix);

        double total = 0;
        for (int i = 0; i < n; ++i) {
            const FlowSource &r = src[i];
            GasSystem::FlowParameters fp;
            fp.k_flow = r.k;
            fp.dt = dt;
            fp.crossSectionArea_0 = r.area;
            fp.crossSectionArea_1 = sinkArea;
            fp.direction_x = 1.0;
            fp.direction_y = 0.0;
            fp.system_0 = r.gas;
            fp.system_1 = &sink;
            const double dn = GasSystem::flow(fp);
            onMoved(i, dn);
            total += dn * M;
        }
        profAdd(9, psolve);
        return total / dt;
    }

    GasSystem::Mix blendMix(const GasSystem::Mix &a, double na, const GasSystem::Mix &b, double nb) {
        const double n = na + nb;
        if (n <= 0) return b;
        GasSystem::Mix m;
        m.p_fuel = (a.p_fuel * na + b.p_fuel * nb) / n;
        m.p_o2 = (a.p_o2 * na + b.p_o2 * nb) / n;
        m.p_inert = (a.p_inert * na + b.p_inert * nb) / n;
        return m;
    }

    FlowSource makeSource(GasSystem *g, double area, double k) {
        const int dof = g->degreesOfFreedom();
        return { g, g->pressure() + g->dynamicPressure(1.0, 0.0), g->temperature(),
            g->heatCapacityRatio(), GasSystem::chokedFlowLimit(dof), GasSystem::chokedFlowRate(dof), area, k };
    }
}

void PistonEngineSimulator::settleIntakePlenum(Intake *intake) {
    // Main thread, before the couplings: what the runner pipes' open ends exchanged with the
    // plenum in the previous step's pipe phase goes into the plenum, then its state is recorded
    // for this step's pipe phase. (The plenum is shared by all runners of the intake; doing this
    // here makes the cylinder groups independent tasks.)
    const double M = units::AirMolecularMass;
    GasSystem &plenum = intake->m_system;
    const int cylinders = m_engine->getCylinderCount();
    for (int j = 0; j < cylinders; ++j) {
        if (intake->getRunnerPipe(j) == nullptr) continue;
        Intake::RunnerPhase &ph = intake->runnerPhase(j);
        if (!ph.pending) continue;
        double &slugN = intake->runnerSlugN(j);
        if (ph.dm > 0) {
            const double n = ph.dm / M;
            plenum.gainN(n, ph.dE / n, (slugN > ph.pipeN) ? intake->runnerSlugMix(j) : plenum.mix());
        }
        else if (ph.dm < 0) {
            const double n = -ph.dm / M;
            plenum.loseN(n, -ph.dE / n);
        }
        slugN = std::min(slugN, ph.pipeN);
        ph.pending = false;
    }
    intake->m_ambientP = plenum.pressure();
    intake->m_ambientT = plenum.temperature();
    intake->m_plenumMix = plenum.mix();
}

void PistonEngineSimulator::coupleIntakeRunners(Intake *intake, double dt, int j0, int j1) {
    // Intake runner pipes (Xan & Claude, D2), coupling phase for cylinders j0..j1-1. Per cylinder:
    // the port volume and the pipe head exchange gas through an open junction (runner area,
    // Cd 0.9), solved implicitly against the pipe-end response (pressure-dependent: a fixed mass
    // draw at a closed pipe end would feed the quarter-wave mode). Gas pushed back into the pipe
    // is a slug (its mix) that returns first. Reads only this group's ports and pipes and the
    // plenum state recorded by settleIntakePlenum().
    const double M = units::AirMolecularMass;
    for (int j = j0; j < j1; ++j) {
        PipeSolver *pp = intake->getRunnerPipe(j);
        if (pp == nullptr) continue;
        GasSystem &port = m_engine->getChamber(j)->m_intakeRunnerAndManifold;
        const double A = pp->getArea();
        FlowSource src = makeSource(&port, A, 0.9 * A / std::sqrt(M));
        const PipeSolver::Prim hd = pp->cell(0);
        const double Th = hd.p / (hd.r * pp->getGasConstant());
        const double Z = std::sqrt(pp->getGamma() * hd.p / hd.r) / A;
        double &slugN = intake->runnerSlugN(j);
        GasSystem::Mix &slugMix = intake->runnerSlugMix(j);
        const GasSystem::Mix sinkMix = (slugN > 0) ? slugMix : intake->m_plenumMix;
        const GasSystem::Mix portMix = port.mix();
        double mIn = 0, pH = 0;
        ProfClock::time_point pc = profNow();
        const double total = solveFlowsInto(&src, 1, hd.p, Z, intake->runnerLastInflow(j), Th, A, dt, pH,
            [&](int, double dn) {
                mIn += dn * M;
                if (dn > 0) { slugMix = blendMix(slugMix, slugN, portMix, dn); slugN += dn; }
                else slugN = std::max(0.0, slugN + dn);
            }, &sinkMix);
        intake->runnerLastInflow(j) = total;
        profAdd(7, pc);
        Intake::RunnerPhase &ph = intake->runnerPhase(j);
        ph.mIn = mIn;
        ph.portT = src.T;
    }
}

void PistonEngineSimulator::advanceIntakeRunners(Intake *intake, double dt, int j0, int j1) {
    // Pipe phase: independent of the cylinders, so it can run while the main thread does the next
    // step's valve flows. Touches only the runner pipes and the recorded phase state.
    const double M = units::AirMolecularMass;
    for (int j = j0; j < j1; ++j) {
        PipeSolver *pp = intake->getRunnerPipe(j);
        if (pp == nullptr) continue;
        Intake::RunnerPhase &ph = intake->runnerPhase(j);
        pp->setAmbient(intake->m_ambientP, intake->m_ambientT);
        pp->advance(dt, ph.mIn / dt, pp->cp() * ph.portT);
        ph.dm = pp->takeOutletMass();
        ph.dE = pp->takeOutletEnergy();
        ph.pipeN = pp->totalMass() / M;
        ph.pending = true;
    }
}

void PistonEngineSimulator::couplePipeRunners(ExhaustSystem *exhaust, double dt) {
    const double M = units::AirMolecularMass;

    if (exhaust->hasNetwork()) {
        // Pipe network: every runner flows into the head of its own primary pipe (one source,
        // one pipe end: the same implicit solve, no cross-talk at a shared point).
        PipeNetwork *net = exhaust->getNetwork();
        for (int j = 0; j < m_engine->getCylinderCount(); ++j) {
            const int pi = exhaust->pipeInletFor(j);
            if (pi < 0) continue;
            CombustionChamber *chamber = m_engine->getChamber(j);
            CylinderHead *head_ = chamber->getCylinderHead();
            PipeSolver &pp = net->pipe(pi);
            FlowSource src = makeSource(&chamber->m_exhaustRunnerAndPrimary, head_->getExhaustRunnerCrossSectionArea(), exhaust->getPrimaryFlowRate());
            const PipeSolver::Prim hd = pp.cell(0);
            const double Th = hd.p / (hd.r * pp.getGasConstant());
            const double Z = std::sqrt(pp.getGamma() * hd.p / hd.r) / pp.getArea();
            double pH;
            const double total = solveFlowsInto(&src, 1, hd.p, Z, exhaust->getPipeLastInflowOf(pi), Th,
                pp.getArea(), dt, pH,
                [&](int, double dn) { exhaust->pipeInjectTo(pi, dn * M, (dn > 0) ? src.T : Th); });
            exhaust->setPipeLastInflowOf(pi, total);
            if (const char *dbgEnv = pipeDebugEnv()) {
                static long long s_nstep = 0;
                if (j == 0 && exhaust->getIndex() == 0) ++s_nstep;
                const long long start = std::atoll(dbgEnv);
                if (s_nstep >= start && s_nstep < start + 400 && s_nstep % 20 == 0 && exhaust->getIndex() == 0) {
                    const PipeSolver::Prim tail = pp.cell(pp.getCellCount() - 1);
                    std::printf("NETDBG %lld cyl%d runner P %.0f T %.0f | primary head p %.0f u %.1f, tail p %.0f u %.1f | flow %.4f kg/s | cells %d area %.2e\n",
                        s_nstep, j, src.P, src.T, hd.p, hd.u, tail.p, tail.u, total, pp.getCellCount(), pp.getArea());
                }
            }
        }
        return;
    }

    PipeSolver *pipe = exhaust->getPipe();

    // Runners of this exhaust (state after this step's valve flow).
    FlowSource runners[64];
    double runnerEPerMol[64];
    int n = 0;
    for (int j = 0; j < m_engine->getCylinderCount() && n < 64; ++j) {
        CombustionChamber *chamber = m_engine->getChamber(j);
        CylinderHead *head_ = chamber->getCylinderHead();
        if (head_->getExhaustSystem(chamber->getPiston()->getCylinderIndex()) != exhaust) continue;
        GasSystem *g = &chamber->m_exhaustRunnerAndPrimary;
        runnerEPerMol[n] = g->kineticEnergyPerMol();
        runners[n++] = makeSource(g, head_->getExhaustRunnerCrossSectionArea(), exhaust->getPrimaryFlowRate());
    }

    FlowSource source[64];
    int ns = 0;
    if (exhaust->pipeHousing()) {
        // Stage 1: runners -> housing (turbine housing, or an NA merge collector), against the housing's own compliance
        // (adiabatic: dp = gamma p / (rho V) dm). Done implicitly as well: the engine's explicit
        // flow into a small housing overshoots and rings (pressure spikes of ~170 bar seen).
        GasSystem *housing = exhaust->getSystem();
        const double Ph = housing->pressure(), Th0 = housing->temperature();
        const double mass = std::max(1e-9, housing->mass());
        const double Zh = housing->heatCapacityRatio() * Ph * dt / mass;
        double pH;
        const GasSystem::Mix housingMix = housing->mix();
        const double housingEPerMol = (housing->n() > 0) ? housing->kineticEnergyPerMol() : 0.0;
        solveFlowsInto(runners, n, Ph, Zh, 0.0, Th0, exhaust->getCollectorCrossSectionArea(), dt, pH,
            [&](int i, double dn) {
                // (Runners already lost their share in GasSystem::flow; with enthalpy flow the
                // housing gets enthalpy, gamma * e per mol.)
                const double g = GasSystem::enthalpyFlow() ? runners[i].gas->enthalpyRatio() : 1.0;
                if (dn > 0) housing->gainN(dn, g * runnerEPerMol[i], runners[i].gas->mix());
                else if (dn < 0) housing->loseN(-dn, GasSystem::enthalpyFlow() ? housing->outflowEnergyPerMol(-dn) : housingEPerMol);
            });
        (void)housingMix;
        // Turbine nozzle, or for an NA collector a free connection to the pipe.
        const double kOut = exhaust->pipeTurbine() ? exhaust->getTurbineFlowRate() : 5.0 * exhaust->getOutletFlowRate();
        source[ns++] = makeSource(housing, exhaust->getCollectorCrossSectionArea(), kOut);
    }
    else {
        for (int i = 0; i < n; ++i) source[ns++] = runners[i];
    }

    // Stage 2: sources -> pipe head, against the pipe-end response p = p0 + (c/A)(m - m_prev).
    const PipeSolver::Prim head = pipe->cell(0);
    const double Th = head.p / (head.r * pipe->getGasConstant());
    const double Z = std::sqrt(pipe->getGamma() * head.p / head.r) / pipe->getArea();   // [Pa / (kg/s)]
    double pHead;
    const double total = solveFlowsInto(source, ns, head.p, Z, exhaust->getPipeLastInflow(), Th,
        exhaust->getCollectorCrossSectionArea(), dt, pHead,
        [&](int i, double dn) {
            const FlowSource &r = source[i];
            double Tin = (dn > 0) ? r.T : Th;
            if (dn > 0 && exhaust->pipeTurbine()) {
                // The turbine takes work out of the gas: expansion from the housing to the pipe
                // head with 70% isentropic efficiency.
                const double pr = std::min(1.0, pHead / std::max(r.P, 1.0));
                Tin = r.T * (1 - 0.7 * (1 - std::pow(pr, (r.hcr - 1) / r.hcr)));
            }
            exhaust->pipeInject(dn * M, Tin);
        });
    exhaust->setPipeLastInflow(total);
    if (exhaust->pipeTurbine() && ns > 0) exhaust->updateTurbine(source[0].P - pHead, dt);

    if (const char *dbgEnv = pipeDebugEnv()) {
        // Debug (Xan & Claude): ESPIPEDBG=<first fluid step> prints every 10th step for 2000 steps.
        static long long s_step = 0;
        const long long start = std::atoll(dbgEnv);
        if (exhaust->getIndex() == 0) ++s_step;
        if (s_step >= start && s_step < start + 2000 && s_step % 10 == 0) {
            std::printf("PIPEDBG %lld ex%d src0 P %.0f T %.0f | head p %.0f T %.0f | m %.4f kg/s | k %.4g kout %.4g | n %d\n",
                s_step, exhaust->getIndex(), ns > 0 ? source[0].P : 0.0, ns > 0 ? source[0].T : 0.0, pHead, Th, total,
                ns > 0 ? source[0].k : 0.0, exhaust->getOutletFlowRate(), ns);
        }
    }
}

double PistonEngineSimulator::getTotalExhaustFlow() const {
    double totalFlow = 0.0;
    for (int i = 0; i < m_engine->getCylinderCount(); ++i) {
        totalFlow += m_engine->getChamber(i)->getLastTimestepExhaustFlow();
    }

    return totalFlow;
}

void PistonEngineSimulator::collectPipeAudio() {
    // The tailpipe sound of every exhaust with a gas-dynamics pipe, summed, one sample per fluid
    // step; handed to the synthesizer (its pipe input) and kept for the harness.
    m_framePipeP.clear();
    m_framePipeQ.clear();
    if (m_engine == nullptr) return;
    bool any = false;
    for (int i = 0; i < m_engine->getExhaustSystemCount(); ++i) {
        ExhaustSystem *ex = m_engine->getExhaustSystem(i);
        if (!ex->hasPipe()) continue;
        ex->takePipeAudio(m_pipeAudioP, m_pipeAudioQ);
        if (!any) {
            m_framePipeP.swap(m_pipeAudioP);
            m_framePipeQ.swap(m_pipeAudioQ);
            any = true;
        }
        else {
            const size_t n = std::min(m_pipeAudioP.size(), m_framePipeP.size());
            for (size_t k = 0; k < n; ++k) {
                m_framePipeP[k] += m_pipeAudioP[k];
                m_framePipeQ[k] += m_pipeAudioQ[k];
            }
        }
    }
    if (!any) return;

    const double rate = getFluidSimulationFrequency();
    if (!synthesizer().hasPipeAudio() || synthesizer().getPipeAudioRate() != rate) {
        synthesizer().setPipeAudioInput(true, rate);
    }
    synthesizer().writePipeAudio(m_framePipeP.data(), (int)m_framePipeP.size());
}

void PistonEngineSimulator::endFrame() {
    // Pipe work still running on the workers finishes before anything reads its results.
    if (m_pipeWorkers != nullptr) m_pipeWorkers->waitDone();
    collectPipeAudio();
    Simulator::endFrame();

    if (m_engine == nullptr) {
        return;
    }

    const double frameTimestep = simulationSteps() * getTimestep();
    const int cylinderCount = m_engine->getCylinderCount();
    for (int i = 0; i < m_engine->getIntakeCount(); ++i) {
        m_engine->getIntake(i)->m_flowRate /= frameTimestep;
    }
}

void PistonEngineSimulator::destroy() {
    stopPipeWorkers();
    m_pipeTasks.clear();
    if (m_system != nullptr) m_system->reset();

    if (m_crankConstraints != nullptr) delete[] m_crankConstraints;
    if (m_cylinderWallConstraints != nullptr) delete[] m_cylinderWallConstraints;
    if (m_linkConstraints != nullptr) delete[] m_linkConstraints;
    if (m_crankshaftFrictionConstraints != nullptr) delete[] m_crankshaftFrictionConstraints;
    if (m_exhaustFlowStagingBuffer != nullptr) delete[] m_exhaustFlowStagingBuffer;
    if (m_system != nullptr) delete m_system;
    if (m_delayFilters != nullptr) delete[] m_delayFilters;

    m_crankConstraints = nullptr;
    m_cylinderWallConstraints = nullptr;
    m_linkConstraints = nullptr;
    m_crankshaftFrictionConstraints = nullptr;
    m_exhaustFlowStagingBuffer = nullptr;
    m_system = nullptr;

    m_vehicle = nullptr;
    m_transmission = nullptr;
    m_engine = nullptr;
    m_delayFilters = nullptr;
}

void PistonEngineSimulator::writeToSynthesizer() {
    ProfClock::time_point prof = profNow();
    writeToSynthesizer_();
    profAdd(5, prof);
}

void PistonEngineSimulator::writeToSynthesizer_() {
    const int exhaustSystemCount = m_engine->getExhaustSystemCount();
    for (int i = 0; i < exhaustSystemCount; ++i) {
        m_exhaustFlowStagingBuffer[i] = 0;
    }

    const double attenuation = std::min(std::abs(filteredEngineSpeed()), 40.0) / 40.0;
    const double attenuation_3 = attenuation * attenuation * attenuation;

    const double timestep = getTimestep();
    const int cylinderCount = m_engine->getCylinderCount();

    if (m_afterfireEnabled) {
        m_afterfire.update(
            timestep,
            m_engine->getManifoldPressure() / units::pressure(1.0, units::atm),
            m_engine->getRpm(),
            m_engine->getIgnitionModule()->m_enabled);
    }

    for (int i = 0; i < cylinderCount; ++i) {
        Piston *piston = m_engine->getPiston(i);
        CylinderBank *bank = piston->getCylinderBank();
        CylinderHead *head = m_engine->getHead(bank->getIndex());
        ExhaustSystem *exhaust = head->getExhaustSystem(piston->getCylinderIndex());
        CombustionChamber *chamber = m_engine->getChamber(i);

        const double exhaustLength =
            head->getHeaderPrimaryLength(piston->getCylinderIndex())
            + exhaust->getLength();

        double exhaustFlow =
            attenuation_3 * 1600 * (
                1.0 * (chamber->m_exhaustRunnerAndPrimary.pressure() - units::pressure(1.0, units::atm))
                + 0.1 * chamber->m_exhaustRunnerAndPrimary.dynamicPressure(1.0, 0.0)
                + 0.1 * chamber->m_exhaustRunnerAndPrimary.dynamicPressure(-1.0, 0.0));

        if (m_afterfireEnabled) {
            exhaustFlow += attenuation_3 * 1600 * m_afterfire.sample(
                i,
                head->exhaustValveLift(piston->getCylinderIndex()),
                exhaust->getAfterfire(),
                timestep);
        }

        const double delayedExhaustPulse =
            m_delayFilters[i].fast_f(exhaustFlow);

        ExhaustSystem *exhaustSystem = head->getExhaustSystem(piston->getCylinderIndex());
        m_exhaustFlowStagingBuffer[exhaustSystem->getIndex()] +=
            head->getSoundAttenuation(piston->getCylinderIndex())
            * (exhaustSystem->getAudioVolume() * delayedExhaustPulse / cylinderCount)
            * (1 / (exhaustLength * exhaustLength));
    }

    // Control channels (Xan & Claude): engine load for the exhaust rasp, then
    // the turbo/supercharger sound layer.
    m_exhaustFlowStagingBuffer[exhaustSystemCount] =
        m_engine->getManifoldPressure() / units::pressure(1.0, units::atm);

    if (m_engine->getForcedInductionCount() > 0) {
        const TurboSound::Controls c = m_engine->getForcedInduction(0)->getSoundControls(
            m_engine->getSpeed(), m_engine->getRedline());
        m_exhaustFlowStagingBuffer[exhaustSystemCount + 1] = c.spool;
        m_exhaustFlowStagingBuffer[exhaustSystemCount + 2] = c.load;
        m_exhaustFlowStagingBuffer[exhaustSystemCount + 3] = c.vent;
        m_exhaustFlowStagingBuffer[exhaustSystemCount + 4] = c.surge;
    }

    synthesizer().writeInput(m_exhaustFlowStagingBuffer);
}

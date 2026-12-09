#ifndef ATG_ENGINE_SIM_AFTERFIRE_H
#define ATG_ENGINE_SIM_AFTERFIRE_H

// Overrun pops and crackles (Xan & Claude).
//
// On overrun (closed throttle, engine driven by the wheels) unburnt mixture
// reaches a hot exhaust and ignites there. The engine simulator has no exhaust
// combustion, so this adds the effect: each exhaust valve opening may produce
// a short, ragged pressure spike in that cylinder's exhaust signal, which then
// goes through the header delay, the pipe IR and the rest of the audio chain.
//   - Exhaust "heat" follows engine load quickly and cools over seconds:
//     a long pull followed by a lift-off pops a lot, idling does not.
//   - The first ~0.4 s after lifting from high load favours bigger bangs.
//   - Probability and size scale with the per-exhaust "afterfire" amount.
// Deterministic (fixed seed), so renders are repeatable.

#include <cstdint>
#include <vector>

class Afterfire {
    public:
        void initialize(int cylinders, uint32_t seed = 2026u);

        // Once per simulation step. manifoldPressure in atm.
        void update(double dt, double manifoldPressure, double rpm, bool ignition);

        // Per cylinder and step: extra exhaust pressure [Pa] to add.
        double sample(int cylinder, double exhaustValveLift, double amount, double dt);

        double getHeat() const { return m_heat; }
        bool isOverrun() const { return m_overrun; }
        int getPopCount() const { return m_popCount; }
        bool isPopping() const;   // any cylinder currently popping

    protected:
        struct Pop {
            double time = 0;       // [s] since start
            double duration = 0;   // [s]
            double amplitude = 0;  // [Pa]
            double tau = 0;        // [s] decay
        };

        double uniform();

        std::vector<double> m_lastLift;
        std::vector<Pop> m_pops;
        uint32_t m_rng = 2026u;

        double m_heat = 0;
        double m_rpm = 0;
        bool m_overrun = false;
        double m_overrunTime = 0;
        double m_peakHeatAtLift = 0;
        int m_popCount = 0;
};

#endif /* ATG_ENGINE_SIM_AFTERFIRE_H */

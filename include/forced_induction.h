#ifndef ATG_ENGINE_SIM_FORCED_INDUCTION_H
#define ATG_ENGINE_SIM_FORCED_INDUCTION_H

#include "function.h"
#include "turbo_sound.h"

// Turbocharger / supercharger (Xan & Claude).
//
// Not a fluid-dynamic compressor model: the boost target comes from a script
// curve (engine speed -> gauge pressure, i.e. the wastegate / pulley setting
// at full load), and the part adds the dynamics around it:
//   - turbo: the shaft "spool" follows the target scaled by engine load
//     (manifold / inlet pressure ratio), with separate up/down time constants,
//     so you get lag, and boost that survives a quick lift-off;
//   - blow-off valve: vents the boost when the manifold goes into vacuum;
//   - charge temperature from compressor efficiency and intercooler;
//   - turbine backpressure on the linked exhaust systems.
class ForcedInduction {
    public:
        enum class Type {
            Turbocharger,
            Supercharger
        };

        struct Parameters {
            Type type = Type::Turbocharger;

            // Engine speed [rad/s] -> boost target [Pa gauge]
            Function *boostCurve = nullptr;

            // Time constants [s]
            double spoolUpTime = 0.6;
            double spoolDownTime = 1.0;
            double bovVentTime = 0.15;    // <= 0: no blow-off/bypass valve
            double pressureResponseTime = 0.05;

            // Charge temperature
            double compressorEfficiency = 0.7;
            double intercoolerEfficiency = 0.0;  // 0 = none, 1 = perfect
            double ambientTemperature = 0.0;     // [K], set in the constructor

            // Exhaust gauge pressure at the turbine = ratio * boost (turbo only)
            double backpressureRatio = 1.0;

            // Sound layer (whistle / whoosh / blow-off / flutter)
            TurboSound::Parameters sound;
        };

    public:
        ForcedInduction();
        ~ForcedInduction();

        void initialize(const Parameters &params);

        // engineSpeed [rad/s], manifoldPressure: average absolute pressure of the
        // intakes this unit feeds [Pa].
        void process(double dt, double engineSpeed, double manifoldPressure);

        Type getType() const { return m_type; }

        double getTargetBoost() const { return m_target; }       // [Pa gauge]
        double getMaxTargetBoost() const;                        // [Pa gauge], max of the curve
        double getSpool() const { return m_spool; }              // [Pa gauge]
        double getBoost() const { return m_boost; }              // [Pa gauge]
        double getInletPressure() const;                         // [Pa abs]
        double getChargeTemperature() const { return m_chargeTemperature; } // [K]
        double getBackpressure() const;                          // [Pa gauge]
        bool isVenting() const { return m_venting; }
        bool isSurging() const { return m_surge > 0; }
        double getLoad() const { return m_load; }

        const TurboSound::Parameters &getSoundParameters() const { return m_soundParameters; }

        // Control signals for the sound layer; redline [rad/s] scales the
        // supercharger whine (belt driven, follows engine speed).
        TurboSound::Controls getSoundControls(double engineSpeed, double redline) const;

    protected:
        Type m_type;
        Function *m_boostCurve;

        double m_spoolUpTime;
        double m_spoolDownTime;
        double m_bovVentTime;
        double m_pressureResponseTime;
        double m_compressorEfficiency;
        double m_intercoolerEfficiency;
        double m_ambientTemperature;
        double m_backpressureRatio;
        TurboSound::Parameters m_soundParameters;

        double m_target;
        double m_spool;
        double m_boost;
        double m_chargeTemperature;
        bool m_venting;
        double m_load;
        double m_surge;   // [Pa gauge] boost trapped against a closed throttle (no BOV)
};

#endif /* ATG_ENGINE_SIM_FORCED_INDUCTION_H */

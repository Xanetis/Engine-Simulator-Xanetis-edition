#include "../include/forced_induction.h"

#include "../include/units.h"

#include <algorithm>
#include <cmath>

namespace {
    // Fraction of the way to the target after dt with time constant tau.
    double approach(double tau, double dt) {
        return (tau <= 0) ? 1.0 : 1.0 - std::exp(-dt / tau);
    }
}

ForcedInduction::ForcedInduction() {
    m_type = Type::Turbocharger;
    m_boostCurve = nullptr;

    m_spoolUpTime = 0;
    m_spoolDownTime = 0;
    m_bovVentTime = 0;
    m_pressureResponseTime = 0;
    m_compressorEfficiency = 0.7;
    m_intercoolerEfficiency = 0;
    m_ambientTemperature = units::celcius(25.0);
    m_backpressureRatio = 0;

    m_target = 0;
    m_spool = 0;
    m_boost = 0;
    m_chargeTemperature = m_ambientTemperature;
    m_venting = false;
    m_load = 0;
    m_surge = 0;
}

ForcedInduction::~ForcedInduction() {
    /* void */
}

void ForcedInduction::initialize(const Parameters &params) {
    m_type = params.type;
    m_boostCurve = params.boostCurve;
    m_spoolUpTime = params.spoolUpTime;
    m_spoolDownTime = params.spoolDownTime;
    m_bovVentTime = params.bovVentTime;
    m_pressureResponseTime = params.pressureResponseTime;
    m_compressorEfficiency = std::clamp(params.compressorEfficiency, 0.1, 1.0);
    m_intercoolerEfficiency = std::clamp(params.intercoolerEfficiency, 0.0, 1.0);
    m_ambientTemperature = (params.ambientTemperature > 0)
        ? params.ambientTemperature
        : units::celcius(25.0);
    m_backpressureRatio = std::max(0.0, params.backpressureRatio);
    m_soundParameters = params.sound;
    m_load = 0;
    m_surge = 0;

    m_target = 0;
    m_spool = 0;
    m_boost = 0;
    m_chargeTemperature = m_ambientTemperature;
    m_venting = false;
}

void ForcedInduction::process(double dt, double engineSpeed, double manifoldPressure) {
    const double atm = units::pressure(1.0, units::atm);

    m_target = (m_boostCurve != nullptr)
        ? std::max(0.0, m_boostCurve->sampleTriangle(std::abs(engineSpeed)))
        : 0.0;

    // Load: how much of the inlet pressure reaches the manifold. ~0.95 at wide open
    // throttle, ~0.3 at idle. Exhaust energy (and so turbine drive) grows with it;
    // the wastegate holds the target once the throttle is (nearly) wide open.
    const double inletPressure = getInletPressure();
    const double ratio = manifoldPressure / inletPressure;
    const double drive = std::clamp((ratio - 0.35) / (0.9 - 0.35), 0.0, 1.0);
    m_load = std::clamp(ratio, 0.0, 1.0);

    if (m_type == Type::Turbocharger) {
        const double spoolTarget = m_target * drive;
        const double tau = (spoolTarget > m_spool) ? m_spoolUpTime : m_spoolDownTime;
        m_spool += (spoolTarget - m_spool) * approach(tau, dt);
    }
    else {
        // Belt driven: boost follows engine speed immediately.
        m_spool = m_target;
    }

    // Blow-off / bypass valve: held open by manifold vacuum. It "vents" (audible
    // dump) only while there is still pressure upstream of the throttle.
    const bool valveOpen = m_bovVentTime > 0 && manifoldPressure < 0.85 * atm;
    m_venting = valveOpen && m_boost > units::pressure(0.02, units::bar);

    // Without a blow-off valve the charge surges back through the compressor
    // and bleeds away in a few surge cycles (~0.4 s).
    const bool surging = m_bovVentTime <= 0 && manifoldPressure < 0.85 * atm;
    m_surge = surging ? m_boost : 0.0;

    if (valveOpen) {
        m_boost += (0.0 - m_boost) * approach(m_bovVentTime, dt);
    }
    else if (surging) {
        m_boost += (0.0 - m_boost) * approach(0.4, dt);
    }
    else {
        m_boost += (m_spool - m_boost) * approach(m_pressureResponseTime, dt);
    }
    m_boost = std::max(0.0, m_boost);

    // Adiabatic compression with compressor efficiency, then the intercooler.
    const double pr = (atm + m_boost) / atm;
    const double t1 = m_ambientTemperature;
    const double t2 = t1 * (1.0 + (std::pow(pr, 0.2857) - 1.0) / m_compressorEfficiency);
    m_chargeTemperature = t2 - m_intercoolerEfficiency * (t2 - t1);
}

double ForcedInduction::getMaxTargetBoost() const {
    if (m_boostCurve == nullptr) return 0.0;

    double y0 = 0, y1 = 0;
    m_boostCurve->getRange(&y0, &y1);
    return std::max(0.0, y1);
}

TurboSound::Controls ForcedInduction::getSoundControls(double engineSpeed, double redline) const {
    TurboSound::Controls c;
    const double maxBoost = std::max(getMaxTargetBoost(), units::pressure(0.1, units::bar));

    if (m_type == Type::Turbocharger) {
        // Pressure ratio grows ~ with the square of shaft speed.
        c.spool = (float)std::sqrt(std::max(0.0, m_spool) / maxBoost);
    }
    else {
        c.spool = (redline > 0) ? (float)(std::abs(engineSpeed) / redline) : 0.0f;
    }

    c.load = (float)m_load;
    c.vent = m_venting ? (float)(m_boost / maxBoost) : 0.0f;
    c.surge = (float)(m_surge / maxBoost);
    return c;
}

double ForcedInduction::getInletPressure() const {
    return units::pressure(1.0, units::atm) + m_boost;
}

double ForcedInduction::getBackpressure() const {
    return (m_type == Type::Turbocharger)
        ? m_backpressureRatio * m_boost
        : 0.0;
}

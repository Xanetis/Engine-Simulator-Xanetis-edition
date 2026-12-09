#include "../include/afterfire.h"

#include "../include/units.h"

#include <algorithm>
#include <cmath>

void Afterfire::initialize(int cylinders, uint32_t seed) {
    m_lastLift.assign(cylinders, 0.0);
    m_pops.assign(cylinders, Pop());
    m_rng = (seed == 0) ? 2026u : seed;
    m_heat = 0;
    m_rpm = 0;
    m_overrun = false;
    m_overrunTime = 0;
    m_peakHeatAtLift = 0;
}

bool Afterfire::isPopping() const {
    for (const Pop &p : m_pops) if (p.duration > 0) return true;
    return false;
}

double Afterfire::uniform() {
    m_rng ^= m_rng << 13;
    m_rng ^= m_rng >> 17;
    m_rng ^= m_rng << 5;
    return (double)(m_rng & 0xFFFFFF) / (double)0xFFFFFF;
}

void Afterfire::update(double dt, double manifoldPressure, double rpm, bool ignition) {
    // Exhaust heat: ~0 at idle, ~1 at wide-open throttle, up to 1.5 with boost.
    const double target = std::clamp((manifoldPressure - 0.35) / 0.65, 0.0, 1.5);
    const double tau = (target > m_heat) ? 0.4 : 5.0;
    m_heat += (target - m_heat) * (1.0 - std::exp(-dt / tau));

    m_rpm = rpm;
    const bool overrun = ignition && manifoldPressure < 0.45 && rpm > 1800.0;
    if (overrun && !m_overrun) {
        m_overrunTime = 0;
        m_peakHeatAtLift = m_heat;
    }
    else if (overrun) {
        m_overrunTime += dt;
    }
    m_overrun = overrun;
}

double Afterfire::sample(int cylinder, double exhaustValveLift, double amount, double dt) {
    if (cylinder < 0 || cylinder >= (int)m_pops.size()) return 0.0;

    // Exhaust valve opening event.
    const double threshold = units::distance(0.5, units::mm);
    const bool opening = exhaustValveLift > threshold && m_lastLift[cylinder] <= threshold;
    m_lastLift[cylinder] = exhaustValveLift;

    Pop &pop = m_pops[cylinder];

    if (opening && amount > 0 && m_overrun && pop.duration <= 0) {
        const double rpmFactor = std::clamp((m_rpm - 1500.0) / 4000.0, 0.0, 1.0);
        const bool liftOff = m_overrunTime < 0.4 && m_peakHeatAtLift > 0.6;

        double p = 0.08 * amount * m_heat * rpmFactor;
        if (liftOff) p *= 3.0;
        p = std::min(p, 0.9);

        if (uniform() < p) {
            // Mostly small crackles, sometimes a big pop (heavy-tailed size).
            const double u = uniform();
            const double size = 0.3 + 1.7 * u * u * u;
            ++m_popCount;
            pop.time = 0;
            pop.duration = (2.0 + 5.0 * uniform()) * 1e-3;
            pop.tau = pop.duration * 0.35;
            pop.amplitude = units::pressure(1.0, units::bar)
                * size * std::sqrt(amount) * (0.5 + m_heat) * (liftOff ? 1.5 : 1.0);
        }
    }

    if (pop.duration <= 0) return 0.0;

    const double t = pop.time;
    pop.time += dt;
    if (pop.time >= pop.duration) {
        pop.duration = 0;
    }

    // Fast attack, exponential decay, ragged (burning gas pockets).
    const double attack = std::min(1.0, t / 0.3e-3);
    const double envelope = attack * std::exp(-t / pop.tau);
    const double ragged = 0.35 + 0.65 * uniform();
    return pop.amplitude * envelope * ragged;
}

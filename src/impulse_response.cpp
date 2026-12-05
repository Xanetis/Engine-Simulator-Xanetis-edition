#include "../include/impulse_response.h"

ImpulseResponse::ImpulseResponse() {
    m_volume = 1.0;
}

ImpulseResponse::~ImpulseResponse() {
    /* void */
}

void ImpulseResponse::initialize(
    const std::string &filename,
    double volume)
{
    m_filename = filename;
    m_volume = volume;
}

void ImpulseResponse::initializeGenerated(
    const std::vector<int16_t> &samples,
    double volume,
    const std::string &label)
{
    m_samples = samples;
    m_volume = volume;
    m_filename = label;
}

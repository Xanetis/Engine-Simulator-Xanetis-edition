#ifndef ATG_ENGINE_SIM_IMPULSE_RESPONSE_H
#define ATG_ENGINE_SIM_IMPULSE_RESPONSE_H

#include <string>
#include <vector>
#include <cstdint>

class ImpulseResponse {
public:
    ImpulseResponse();
    virtual ~ImpulseResponse();

    void initialize(const std::string &filename, double volume);
    std::string getFilename() const { return m_filename; }
    double getVolume() const { return m_volume; }

    // Generated in memory (Xan & Claude): samples instead of a .wav file;
    // the filename is then only a descriptive label.
    void initializeGenerated(const std::vector<int16_t> &samples, double volume, const std::string &label);
    bool isGenerated() const { return !m_samples.empty(); }
    const std::vector<int16_t> &getSamples() const { return m_samples; }

protected:
    std::string m_filename;
    double m_volume;
    std::vector<int16_t> m_samples;
};

#endif /* ATG_ENGINE_SIM_IMPULSE_RESPONSE_H */

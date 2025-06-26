#pragma once
#include "ParticleContainer.h"
#include "limits"

struct ThermostatConfig {
    double T_init     = 0.0;
    double T_target   = std::numeric_limits<double>::quiet_NaN();
    std::size_t n_step = 0;
    double dT_max     = std::numeric_limits<double>::infinity();
    bool gradual      = false;
    bool brownianInit = false;
};

class VelocityScalingThermostat {
public:
    explicit VelocityScalingThermostat(ThermostatConfig cfg) : cfg_(cfg) {}
    void operator()(ParticleContainer& container, std::size_t step) const;
    void brownianKick(ParticleContainer& container) const;

private:
    double currentTemperature(ParticleContainer& container) const;
    ThermostatConfig cfg_;
};

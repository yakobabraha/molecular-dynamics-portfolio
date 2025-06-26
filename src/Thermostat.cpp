#include "Thermostat.h"
#include "utils/MaxwellBoltzmannDistribution.h"
#include <cmath>

void VelocityScalingThermostat::brownianKick(ParticleContainer& c) const {
    if (!cfg_.brownianInit) return;
    constexpr std::size_t dim = 3;

    // 1) Draw Maxwell–Boltzmann velocities
    c.forEachParticle([&](Particle& p) {
        const double σ = std::sqrt(cfg_.T_init / p.getM());
        const auto v = maxwellBoltzmannDistributedVelocity(σ, dim);
        for (std::size_t d = 0; d < dim; ++d) {
            p.getV()[d] = v[d];
        }
    });

    // 2) Compute the actual temperature from these velocities
    double T_cur = currentTemperature(c);
    if (T_cur <= 0.0) return;

    // 3) Rescale every velocity so that the resulting temperature == T_init
    const double β = std::sqrt(cfg_.T_init / T_cur);
    c.forEachParticle([&](Particle& p) {
        for (std::size_t d = 0; d < dim; ++d) {
            p.getV()[d] *= β;
        }
    });
}

double VelocityScalingThermostat::currentTemperature(ParticleContainer& c) const {
    double E = 0.0;
    c.forEachParticle([&](const Particle& p) {
        E += 0.5 * p.getM() * (p.getV()[0]*p.getV()[0] +
                               p.getV()[1]*p.getV()[1] +
                               p.getV()[2]*p.getV()[2]);
    });
    constexpr int dim = 3;
    return (2.0 * E) / (dim * c.getParticleNum());
}

void VelocityScalingThermostat::operator()(ParticleContainer& c, std::size_t step) const {
    if (cfg_.n_step == 0 || step % cfg_.n_step) return;

    double T_cur = currentTemperature(c);
    double T_tar = std::isnan(cfg_.T_target) ? cfg_.T_init : cfg_.T_target;

    if (cfg_.gradual && std::abs(T_tar - T_cur) > cfg_.dT_max)
        T_tar = T_cur + std::copysign(cfg_.dT_max, T_tar - T_cur);

    if (T_cur == 0.0) return;

    const double beta = std::sqrt(T_tar / T_cur);
    c.forEachParticle([&](Particle& p) {
        for (int d = 0; d < 3; ++d) p.getV()[d] *= beta;
    });
}

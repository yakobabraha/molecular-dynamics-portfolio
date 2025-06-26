#ifndef DISC_GENERATOR_HPP
#define DISC_GENERATOR_HPP

#include <array>
#include "ParticleContainer.h"

class DiscGenerator {
public:
    static void generateDisc(ParticleContainer& container,
                             std::array<double, 2> center,
                             int radius,
                             double h,
                             double mass,
                             std::array<double, 2> velocity,
                             double thermalVelocity,
                             double sigma,
                             double epsilon,
                             int type);
};

#endif // DISC_GENERATOR_HPP

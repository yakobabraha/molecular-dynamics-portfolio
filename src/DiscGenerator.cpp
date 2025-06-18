#include "DiscGenerator.hpp"
#include "Particle.h"
#include <cmath>
#include <random>
#include <spdlog/spdlog.h>

void DiscGenerator::generateDisc(ParticleContainer& container,
                                 std::array<double, 2> center,
                                 int radius,
                                 double h,
                                 double mass,
                                 std::array<double, 2> velocity,
                                 double thermalVelocity)
{
    std::default_random_engine gen;
    std::normal_distribution<double> thermal(0.0, thermalVelocity);


    // Grid size: [-radius, radius] in both x and y
    for (int i = -radius; i <= radius; ++i) {
        for (int j = -radius; j <= radius; ++j) {

            // Check if inside the disc (Euclidean distance <= radius^2)
            if (i * i + j * j <= radius * radius) {
                double x = center[0] + i * h;
                double y = center[1] + j * h;


                std::array<double, 3> pos = {x, y, 0.0};
                std::array<double, 3> vel = {
                    velocity[0] + thermal(gen),
                    velocity[1] + thermal(gen),
                    0.0
            };

                container.addParticle(Particle(pos, vel, mass));
            }
        }
    }

}

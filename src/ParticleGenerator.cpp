//
// Created by niko on 22.05.2025.
//

#include "ParticleGenerator.h"
#include "utils/MaxwellBoltzmannDistribution.h"

void ParticleGenerator::generateCuboid(ParticleContainer& container,
                                     const std::array<double, 3>& origin,
                                     const std::array<int, 3>& dimensions,
                                     double h,
                                     double m,
                                     const std::array<double, 3>& baseVelocity,
                                     double thermalVel) {

    for (int i = 0; i < dimensions[0]; ++i) {
        for (int j = 0; j < dimensions[1]; ++j) {
            for (int k = 0; k < dimensions[2]; ++k) {

                // Compute position in the grid
                std::array<double, 3> x = {
                        origin[0] + i * h,
                        origin[1] + j * h,
                        origin[2] + k * h
                };

                // Get thermal component
                std::array<double, 3> thermal = maxwellBoltzmannDistributedVelocity(thermalVel, 3);

                // Add thermal to base velocity
                std::array<double, 3> v = {
                        baseVelocity[0] + thermal[0],
                        baseVelocity[1] + thermal[1],
                        baseVelocity[2] + thermal[2]
                };

                // Insert particle
                container.emplaceParticle(x, v, m, 0); // type = 0
            }
        }
    }
}

void ParticleGenerator::generateDisc(ParticleContainer& container,
                                     const std::array<double, 3>& center,
                                     double h,
                                     int radiusInParticles,
                                     double m,
                                     const std::array<double, 3>& baseVelocity,
                                     double thermalVel) {
    double radius = radiusInParticles * h;
    // for loop through square around the disc
    for (int i = -radiusInParticles; i <= radiusInParticles; ++i) {
        for (int j = -radiusInParticles; j <= radiusInParticles; ++j) {

            double distance_x = i * h;
            double distance_y = j * h;
            double distance_squared = distance_x * distance_x + distance_y * distance_y;
            // create only particles within the radius (squared instead of using sqrt for performance)
            if (distance_squared <= radius * radius) {
                std::array<double, 3> x = {
                    center[0] + distance_x,
                    center[1] + distance_y,
                    center[2]
                };

                std::array<double, 3> thermal = maxwellBoltzmannDistributedVelocity(thermalVel, 3);
                std::array<double, 3> v = {
                    baseVelocity[0] + thermal[0],
                    baseVelocity[1] + thermal[1],
                    baseVelocity[2] + thermal[2]
                };

                container.emplaceParticle(x, v, m, 0);
            }
        }
    }
}

//
// Created by niko on 22.05.2025.
//

#include "CuboidGenerator.h"
#include "utils/MaxwellBoltzmannDistribution.h"

void CuboidGenerator::generateCuboid(ParticleContainer& container,
                                     const std::array<double, 3>& origin,
                                     const std::array<int, 3>& dimensions,
                                     double h,
                                     double m,
                                     const std::array<double, 3>& baseVelocity,
                                     double thermalVel,
                                     double sigma,
                                     double epsilon,
                                     int type) {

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
                        baseVelocity[2]
                };

                // Insert particle
                container.emplaceParticle(x, v, m, type, sigma, epsilon);
            }
        }
    }
}

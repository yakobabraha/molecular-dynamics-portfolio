#include "MembraneGenerator.h"
#include "utils/MaxwellBoltzmannDistribution.h"
#include "Particle.h"

#include <vector>

void MembraneGenerator::generateMembrane(ParticleContainer& container,
                                         const std::array<double, 3>& origin,
                                         int width,
                                         int height,
                                         double spacing,
                                         double mass,
                                         double sigma,
                                         double epsilon,
                                         int type) {

    std::vector<std::vector<Particle*>> particleGrid(width, std::vector<Particle*>(height));

    for (int i = 0; i < width; ++i) {
        for (int j = 0; j < height; ++j) {
            std::array<double, 3> pos = {
                    origin[0] + i * spacing,
                    origin[1] + j * spacing,
                    origin[2]
            };

            std::array<double, 3> vel = maxwellBoltzmannDistributedVelocity(0.0, 3);  // No initial thermal motion

            Particle& p = container.emplaceParticle(pos, vel, mass, type, sigma, epsilon, 0);  // state = 0
            p.setMembraneGridPosition(i, j);
            particleGrid[i][j] = &p;
        }
    }

    // Link neighbors (x, y, and diagonal)
    for (int i = 0; i < width; i++) {
        for (int j = 0; j < height; j++) {
            Particle* center = particleGrid[i][j];
            std::vector<std::pair<int, int>> neighborOffsets = {
                    {-1, 0}, {1, 0}, {0, -1}, {0, 1},     // direct
                    {-1, -1}, {-1, 1}, {1, -1}, {1, 1}    // diagonal
            };

            for (auto [dx, dy] : neighborOffsets) {
                int ni = i + dx;
                int nj = j + dy;
                if (ni >= 0 && ni < (width - 1) && nj >= 0 && nj < (height - 1)) {
                    center->addNeighbor(particleGrid[ni][nj]);
                }
            }
        }
    }
}

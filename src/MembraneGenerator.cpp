// MembraneGenerator.cpp

#include "MembraneGenerator.h"
#include "utils/MaxwellBoltzmannDistribution.h"
#include "Particle.h"

#include <map>

void MembraneGenerator::generateMembrane(ParticleContainer& container,
                                         const std::array<double, 3>& origin,
                                         int width,
                                         int height,
                                         double spacing,
                                         double mass,
                                         double sigma,
                                         double epsilon,
                                         int type) {
    // --- PHASE 1: insert all particles, tag (i,j) on each ---
    for (int i = 0; i < width; ++i) {
        for (int j = 0; j < height; ++j) {
            std::array<double,3> pos {{
                                              origin[0] + i * spacing,
                                              origin[1] + j * spacing,
                                              origin[2]
                                      }};
            std::array<double,3> vel = maxwellBoltzmannDistributedVelocity(0.0, 3);

            Particle& p = container.emplaceParticle(pos, vel, mass, type, sigma, epsilon, 0);
            p.setMembraneGridPosition(i, j);
        }
    }

    // --- PHASE 2: build a map from (i,j) to Particle* after all insertions ---
    std::map<std::pair<int,int>, Particle*> grid;
    container.forEachParticle([&](Particle& p){
        auto [i,j] = p.getMembraneGridPosition();
        // only include the ones we just tagged
        if (i >= 0 && i < width && j >= 0 && j < height) {
            grid[{i,j}] = &p;
        }
    });

    // --- PHASE 3: link each particle to its 8 neighbors if present ---
    static const std::pair<int,int> OFFSETS[] = {
            {-1,0},{1,0},{0,-1},{0,1},
            {-1,-1},{-1,1},{1,-1},{1,1}
    };

    for (auto& [ ij, center ] : grid) {
        auto [i,j] = ij;
        for (auto [dx,dy] : OFFSETS) {
            auto it = grid.find({i+dx, j+dy});
            if (it != grid.end()) {
                center->addNeighbor(it->second);
            }
        }
    }
}

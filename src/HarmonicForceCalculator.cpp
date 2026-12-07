// src/HarmonicForceCalculator.cpp

#include "HarmonicForceCalculator.h"
#include <cmath>
#include <array>
#include <unordered_map>

HarmonicForceCalculator::HarmonicForceCalculator(double k_, double r0_)
        : k(k_), r0(r0_)
{ }

void HarmonicForceCalculator::computeForces(ParticleContainer& container) {
    std::unordered_map<Particle::MembraneId, Particle*> particles;
    container.forEachParticle([&](Particle& p) {
        if (p.getMembraneId() != 0) {
            particles.emplace(p.getMembraneId(), &p);
        }
    }, true);

    for (const auto& [id, particle] : particles) {
        Particle& pi = *particle;
        for (Particle::MembraneId neighbor_id : pi.getNeighborIds()) {
            if (neighbor_id <= id) continue;

            const auto neighbor = particles.find(neighbor_id);
            if (neighbor == particles.end()) continue;
            Particle& pj = *neighbor->second;

            // compute displacement and distance
            std::array<double,3> dx;
            double r2 = 0.0;
            for (int d = 0; d < 3; ++d) {
                dx[d] = pj.getX()[d] - pi.getX()[d];
                r2   += dx[d]*dx[d];
            }
            double r = std::sqrt(r2);
            if (r < 1e-12) continue;

            // choose rest length (√2·r0 for diagonals)
            double rest = r0;
            if (pi.isDiagonalNeighbor(pj)) rest *= std::sqrt(2.0);

            // spring force magnitude
            double factor = k * (r - rest) / r;

            // apply forces (Newton's 3rd law)
            for (int d = 0; d < 3; ++d) {
                double f = factor * dx[d];
                pi.getF()[d]  += f;
                pj.getF()[d] -= f;
            }
        }
    }
}

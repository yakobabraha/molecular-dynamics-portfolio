//
// Created by niko on 22.05.2025.
//

#include "LennardJonesForceCalculator.h"
#include <cmath>

LennardJonesForceCalculator::LennardJonesForceCalculator(double epsilon, double sigma)
        : epsilon(epsilon), sigma(sigma) {}

void LennardJonesForceCalculator::computeForces(ParticleContainer& container) {
    // Reset all forces to zero
    container.forEachParticle([&](Particle& p) {
        p.getF() = {0.0, 0.0, 0.0};
    });

    container.forEachParticlePair([&](Particle& pi, Particle& pj) {
        std::array<double, 3> r_ij{};
        double r_squared = 0.0;

        // Compute displacement vector and squared distance
        for (int d = 0; d < 3; ++d) {
            r_ij[d] = pi.getX()[d] - pj.getX()[d];
            r_squared += r_ij[d] * r_ij[d];
        }

        // Lorentz-Berthelot mixing rules
        double sigma_i   = pi.getSigma();
        double sigma_j   = pj.getSigma();
        double epsilon_i = pi.getEpsilon();
        double epsilon_j = pj.getEpsilon();

        double sigma_ij   = 0.5 * (sigma_i + sigma_j);
        double epsilon_ij = std::sqrt(epsilon_i * epsilon_j);

        // Repulsive-only cutoff for ghost particles
        const double repulsive_cutoff_squared = std::pow(2.0, 1.0 / 3.0) * sigma_ij * sigma_ij;

        bool isGhostInteraction = (pi.getType() == 1 || pj.getType() == 1);
        if (isGhostInteraction && r_squared >= repulsive_cutoff_squared) {
            return; // Skip attractive part for ghost pairs
        }

        // Compute LJ force components using mixed parameters
        double inv_r2  = 1.0 / r_squared;
        double inv_r6  = std::pow(sigma_ij * sigma_ij * inv_r2, 3);
        double inv_r12 = inv_r6 * inv_r6;

        double scalar = 24.0 * epsilon_ij * inv_r2 * (2 * inv_r12 - inv_r6);

        // Apply forces (Newton's third law), only to normal particles
        for (int d = 0; d < 3; ++d) {
            double force_component = scalar * r_ij[d];
            if (pi.getType() == 0) {
                pi.getF()[d] += force_component;
            }
            if (pj.getType() == 0) {
                pj.getF()[d] -= force_component;
            }
        }
    });
}

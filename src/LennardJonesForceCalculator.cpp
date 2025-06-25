//
// Created by niko on 22.05.2025.
//

#include "LennardJonesForceCalculator.h"
#include <cmath>
LennardJonesForceCalculator::LennardJonesForceCalculator(double epsilon, double sigma)
    : epsilon(epsilon), sigma(sigma) {}

void LennardJonesForceCalculator::computeForces(ParticleContainer& container) {
    // Reset all forces to zero
    container.forEachParticle([&](Particle& p)
    {
        p.getF() = {0.0, 0.0, 0.0};
    });

    container.forEachParticlePair([&](Particle& pi, Particle& pj) {
        std::array<double, 3> r_ij{};
        double r_squared = 0.0;

        for (int d = 0; d < 3; ++d) {
            r_ij[d] = pi.getX()[d] - pj.getX()[d];
            r_squared += r_ij[d] * r_ij[d];
        }
        // Lorentz-Berthelot mixing rules
        double sigma_i = pi.getSigma();
        double sigma_j = pj.getSigma();
        double epsilon_i = pi.getEpsilon();
        double epsilon_j = pj.getEpsilon();

        double sigma_ij = 0.5 * (sigma_i + sigma_j);
        double epsilon_ij = std::sqrt(epsilon_i * epsilon_j);

        // Keep your original repulsive cutoff logic
        const double repulsive_cutoff_squared = std::pow(2.0, 1.0 / 3.0) * sigma_ij * sigma_ij;


        bool isGhostInteraction = (pi.getType() == 1 || pj.getType() == 1);
        if (isGhostInteraction && r_squared >= repulsive_cutoff_squared) {
            return; // Only repulsive interactions with ghost particles
        }

        double inv_r2 = 1.0 / r_squared;
        double inv_r6 = std::pow(sigma * sigma * inv_r2, 3);        // (σ² / r²)^3
        double inv_r12 = inv_r6 * inv_r6;                           // (σ² / r²)^6

        double scalar = 24.0 * epsilon * inv_r2 * (2 * inv_r12 - inv_r6);

        for (int d = 0; d < 3; ++d) {
            double force_component = scalar * r_ij[d];

            // Only normal particles get the forces
            bool pi_is_normal = (pi.getType() == 0);
            bool pj_is_normal = (pj.getType() == 0);
            if (pi_is_normal) {
                pi.getF()[d] += force_component;
            }
            if (pj_is_normal) {
                pj.getF()[d] -= force_component; // Newton's third law
            }
        }
    });
}

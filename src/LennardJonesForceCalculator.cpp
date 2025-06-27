// LennardJonesForceCalculator.cpp
// Optimized: eliminated std::pow, precomputed constants

#include "LennardJonesForceCalculator.h"
#include <cmath>

LennardJonesForceCalculator::LennardJonesForceCalculator() = default;

void LennardJonesForceCalculator::computeForces(ParticleContainer& container) {
    container.forEachParticlePair([&](Particle& pi, Particle& pj) {
        // Displacement and squared distance
        double r_ij[3];
        double r_squared = 0.0;
        for (int d = 0; d < 3; ++d) {
            r_ij[d] = pi.getX()[d] - pj.getX()[d];
            r_squared += r_ij[d] * r_ij[d];
        }

        // Lorentz–Berthelot mixing rules
        const double sigma_i = pi.getSigma();
        const double sigma_j = pj.getSigma();
        const double eps_i   = pi.getEpsilon();
        const double eps_j   = pj.getEpsilon();

        const double sigma_ij = 0.5 * (sigma_i + sigma_j);
        const double eps_ij   = std::sqrt(eps_i * eps_j);

        // Precompute sigma^2 and repulsive cutoff squared (2^(1/3) ~ 1.259921)
        const double sigma2   = sigma_ij * sigma_ij;
        const double rep_cut2 = 1.2599210498948732 * sigma2;

        // Ghost-particle cutoff check
        bool isGhost = (pi.getState() == 1 || pj.getState() == 1);
        if (isGhost && r_squared >= rep_cut2) return;

        // Compute inverse distances
        const double inv_r2   = 1.0 / r_squared;
        const double x        = sigma2 * inv_r2;
        const double inv_r6   = x * x * x;           // eliminated std::pow
        const double inv_r12  = inv_r6 * inv_r6;

        // LJ scalar factor
        const double scalar   = 24.0 * eps_ij * inv_r2 * (2.0 * inv_r12 - inv_r6);

        // Apply forces (Newton's third law)
        for (int d = 0; d < 3; ++d) {
            const double f_comp = scalar * r_ij[d];
            if (pi.getState() != 1) pi.getF()[d] += f_comp;
            if (pj.getState() != 1) pj.getF()[d] -= f_comp;
        }
    });
}

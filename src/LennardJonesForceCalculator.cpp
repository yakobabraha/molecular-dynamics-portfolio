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

void LennardJonesForceCalculator::computeRepulsiveForces(ParticleContainer& container) {
    container.forEachParticlePair([&](Particle& pi, Particle& pj) {
        // 1) Compute squared distance
        double r2 = 0.0;
        double dx[3];
        for (int d = 0; d < 3; ++d) {
            dx[d] = pi.getX()[d] - pj.getX()[d];
            r2  += dx[d]*dx[d];
        }

        // 2) Mixing rules
        double sigma_ij = 0.5 * (pi.getSigma() + pj.getSigma());
        double eps_ij   = std::sqrt(pi.getEpsilon() * pj.getEpsilon());

        // 3) Repulsive cutoff squared: (2^(1/6)*σ)^2 == 2^(1/3)*σ^2
        double sigma2   = sigma_ij * sigma_ij;
        double rc2      = 1.2599210498948732 * sigma2;  // ≈2^(1/3)*σ²
        if (r2 >= rc2) return;  // no force beyond cutoff

        // 4) Repulsive‐only force magnitude: derivative of (σ/r)^12
        double inv_r2  = 1.0 / r2;
        double inv_r6  = (sigma2 * inv_r2);
        inv_r6  = inv_r6 * inv_r6 * inv_r6;   // (σ²/r²)^3 = (σ/r)^6
        double inv_r12 = inv_r6 * inv_r6;           // (σ/r)^12
        double scalar  = 48.0 * eps_ij * inv_r2 * inv_r12;  //  d/dr of (σ/r)^12

        // 5) Apply forces (Newton’s 3rd law)
        for (int d = 0; d < 3; ++d) {
            double f = scalar * dx[d];
            pi.getF()[d] += f;
            pj.getF()[d] -= f;
        }
    });
}

// cubic switching function S(r²)
double Smoothing(double r2, double rl, double rc) {
    double rl2 = rl*rl, rc2 = rc*rc;
    if (r2 <= rl2) return 1.0;
    if (r2 >= rc2) return 0.0;
    double r   = std::sqrt(r2);
    double A   = (r2 - rl2);
    double num = A*A*(3*rc - rl - 2*r);
    double den = (rc - rl)*(rc - rl)*(rc - rl);
    return 1.0 - num/den;
}

// radial derivative dS/dr
double dSdr(double r, double r2, double rl, double rc) {
    double rl2 = rl*rl, rc2 = rc*rc;
    if (r <= rl || r2 >= rc2) return 0.0;
    double A   = (r2 - rl2);
    double B   = (3*rc - rl - 2*r);
    double den = std::pow(rc - rl, 3);
    // d/dr [A^2 * B] = 2*A*(2*r)*B + A^2*(-2)
    double dnum = 4*r*A*B - 2*A*A;
    return -dnum/den;
}

// force magnitude = -d/dr[U_LJ(r) · S(r)]
double SmoothedLJForceMag(double r, double r2,
                                 double eps, double sigma,
                                 double rl, double rc)
{
    if (r2 >= rc*rc || r == 0.0) return 0.0;

    // Basis-LJ: U(r) und dU/dr
    double inv_r2  = (sigma*sigma)/(r2);
    double inv_r6  = inv_r2*inv_r2*inv_r2;
    double inv_r12 = inv_r6*inv_r6;
    double Ulj     = 4.0*eps*(inv_r12 - inv_r6);
    double dUdr    = 24.0*eps*(2.0*inv_r12 - inv_r6)/r;

    // Glättung
    double S  = Smoothing(r2, rl, rc);
    double dS = dSdr(r, r2, rl, rc);

    // F = -[U·dS/dr + S·dU/dr]
    return -(Ulj * dS + S * dUdr);
}



void LennardJonesForceCalculator::computeSmoothedLJForces(
        ParticleContainer& container,
        double eps, double sigma,
        double rl, double rc)
{
    container.forEachParticlePair([&](Particle& pi, Particle& pj) {
        double dx[3], r2 = 0.0;
        for (int d = 0; d < 3; ++d) {
            dx[d] = pi.getX()[d] - pj.getX()[d];
            r2   += dx[d] * dx[d];
        }
        double r  = std::sqrt(r2);
        double Fm = SmoothedLJForceMag(r, r2, eps, sigma, rl, rc);

        if (r > 0.0) {
            for (int d = 0; d < 3; ++d) {
                double f = Fm * dx[d] / r;
                pi.getF()[d] += f;
                pj.getF()[d] -= f;
            }
        }
    });
}
#include "HarmonicForceCalculator.h"

HarmonicForceCalculator::HarmonicForceCalculator(double k, double r0)
    : k(k), r0(r0) {}

void HarmonicForceCalculator::computeForces(ParticleContainer& container) {
    container.forEachParticle([](Particle& p){
        auto& F = p.getF();   // assume this returns std::array<double,3>&
        F.fill(0.0);
    });

    container.forEachParticle([this](Particle& pi) {
        for (auto* pj : pi.getNeighbors()) {
            if (!pj) continue;

            std::array<double, 3> dx;
            double r_squared = 0.0;
            for (int d = 0; d < 3; ++d) {
                dx[d] = pj->getX()[d] - pi.getX()[d];
                r_squared += dx[d] * dx[d];
            }

            double r = std::sqrt(r_squared);
            if (r < 1e-12) continue;

            double expected = r0;
            if (pi.isDiagonalNeighbor(*pj)) {
                expected *= std::sqrt(2.0);
            }

            double factor = k * (r - expected) / r;
            for (int d = 0; d < 3; ++d) {
                double f = factor * dx[d];
                pi.getF()[d] += f;
                pj->getF()[d] -= f;
            }
        }
    });
}





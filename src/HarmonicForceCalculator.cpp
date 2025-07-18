// src/HarmonicForceCalculator.cpp

#include "HarmonicForceCalculator.h"
#include <cmath>
#include <array>

HarmonicForceCalculator::HarmonicForceCalculator(double k_, double r0_)
        : k(k_), r0(r0_)
{ }

void HarmonicForceCalculator::computeForces(ParticleContainer& container) {
    // 1) Clear any old forces
    container.forEachParticle([](Particle& p){
        p.getF().fill(0.0);
    });

    // 2) Walk each particle's neighbor list
    container.forEachParticle([this](Particle& pi){
        Particle* piPtr = &pi;
        for (Particle* pj : pi.getNeighbors()) {
            if (!pj) continue;
            // only handle each unordered pair once
            if (piPtr > pj) continue;

            // compute displacement and distance
            std::array<double,3> dx;
            double r2 = 0.0;
            for (int d = 0; d < 3; ++d) {
                dx[d] = pj->getX()[d] - pi.getX()[d];
                r2   += dx[d]*dx[d];
            }
            double r = std::sqrt(r2);
            if (r < 1e-12) continue;

            // choose rest length (√2·r0 for diagonals)
            double rest = r0;
            if (pi.isDiagonalNeighbor(*pj)) rest *= std::sqrt(2.0);

            // spring force magnitude
            double factor = k * (r - rest) / r;

            // apply forces (Newton's 3rd law)
            for (int d = 0; d < 3; ++d) {
                double f = factor * dx[d];
                pi.getF()[d]  += f;
                pj->getF()[d] -= f;
            }
        }
    });
}

#ifndef GRAVITATIONALFORCECALCULATOR_H
#define GRAVITATIONALFORCECALCULATOR_H

#include "ForceCalculator.h"
#include <cmath>

class GravitationalForceCalculator : public ForceCalculator {
public:
    /**
     * @brief computes gravitational forces for all particles
     *
     * @param container container of all particles
     * @return void
     */
    void computeForces(ParticleContainer& container) override {
        container.forEachParticle([](Particle& p)
        {
            p.getF() = {0.0, 0.0, 0.0};
        });

        container.forEachParticlePair([](Particle& p1, Particle& p2) {
            std::array<double, 3> dx;
            double dist_squared = 0.0;

            for (int i = 0; i < 3; ++i) {
                dx[i] = p2.getX()[i] - p1.getX()[i];
                dist_squared += dx[i] * dx[i];
            }

            double dist = std::sqrt(dist_squared);
            double dist_cubed = dist * dist * dist;
            if (dist_cubed < 1e-12) return;

            double factor = (p1.getM() * p2.getM()) / dist_cubed;

            for (int i = 0; i < 3; ++i) {
                double f = factor * dx[i];
                p1.getF()[i] += f;
                p2.getF()[i] -= f;
            }
        });
    }
};

#endif // GRAVITATIONALFORCECALCULATOR_H
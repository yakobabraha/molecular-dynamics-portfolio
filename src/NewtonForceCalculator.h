#ifndef NEWTONFORCECALCULATOR_H
#define NEWTONFORCECALCULATOR_H

#include "ForceCalculator.h"
#include <cmath>

class NewtonForceCalculator : public ForceCalculator {
public:
    void computeForces(ParticleContainer& container) override {
        for (auto& p : container.getParticles()) {
            p.getF() = {0.0, 0.0, 0.0};
        }

        container.forEachParticlePair([](Particle& p1, Particle& p2) {
            std::array<double, 3> dx;
            double distSquared = 0.0;

            for (int i = 0; i < 3; ++i) {
                dx[i] = p2.getX()[i] - p1.getX()[i];
                distSquared += dx[i] * dx[i];
            }

            double dist = std::sqrt(distSquared);
            double distCubed = dist * dist * dist;
            if (distCubed < 1e-12) return;

            double factor = (p1.getM() * p2.getM()) / distCubed;

            for (int i = 0; i < 3; ++i) {
                double f = factor * dx[i];
                p1.getF()[i] += f;
                p2.getF()[i] -= f;
            }
        });
    }
};

#endif // NEWTONFORCECALCULATOR_H
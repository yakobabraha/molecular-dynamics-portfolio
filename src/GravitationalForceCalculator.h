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

/**
     * @brief Static method that applies a uniform gravitational force F = m * g to each particle
     * @param container The particle container
     * @param g_vector The gravitational acceleration vector (e.g., {0.0, -9.81, 0.0})
     */
    static void applyUniformGravity(ParticleContainer& container, const std::array<double, 3>& g_vector) {
        container.forEachParticle([&g_vector](Particle& p) {
            auto &F = p.getF();
            for (int i = 0; i < 3; ++i) {
                F[i] += p.getM() * g_vector[i];
            }
        });
    }


};

#endif // GRAVITATIONALFORCECALCULATOR_H
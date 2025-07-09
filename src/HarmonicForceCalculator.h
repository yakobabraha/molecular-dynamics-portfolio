#pragma once

#include "ForceCalculator.h"
#include "ParticleContainer.h"
#include "Particle.h"
#include <cmath>

/**
 * @brief Calculates harmonic spring forces between neighboring particles (used for membrane).
 */
class HarmonicForceCalculator : public ForceCalculator {
public:
    HarmonicForceCalculator(double k, double r0);

    /**
     * @brief Applies harmonic forces to each particle and its neighbors.
     * @param container The particle container.
     */
    void computeForces(ParticleContainer& container) override;

private:
    double k;
    double r0;
};
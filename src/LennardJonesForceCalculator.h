//
// Created by niko on 22.05.2025.
//

#ifndef PSEMOLDYN_GROUPA_LENNARDJONESFORCECALCULATOR_H
#define PSEMOLDYN_GROUPA_LENNARDJONESFORCECALCULATOR_H
#pragma once

#include "ForceCalculator.h"
#include "ParticleContainer.h"
/**
 * @file LennardJonesForceCalculator.h
 * @brief Defines the LennardJonesForceCalculator class, which computes inter-particle forces
 *        using the Lennard-Jones potential.
 */

/**
 * @class LennardJonesForceCalculator
 * @brief Computes forces between particles based on the Lennard-Jones potential.
 *
 * This class implements the Lennard-Jones force calculation to simulate
 * short-range interactions between neutral particles. It resets all forces before computation
 * and applies Newton's third law to update both interacting particles symmetrically.
 */
class LennardJonesForceCalculator : public ForceCalculator {
public:
    /**
     * @brief Constructor with user-defined epsilon and sigma.
     * @param epsilon Depth of the potential well.
     * @param sigma Distance at which the potential is zero.
     */
    LennardJonesForceCalculator();
    /**
     * @brief Compute pairwise Lennard-Jones forces on all particles in the container.
     *
     * This function resets all existing forces and then applies the Lennard-Jones
     * potential to compute new forces between all unordered particle pairs.
     *
     * @param container A reference to the ParticleContainer holding all particles.
     */
    void computeForces(ParticleContainer& container) override;


    /// @brief Repulsive‐only LJ truncated at 2^(1/6)·σ: for membrane self‐penetration prevention.
    ///
    /// Only the 1/r^12 term is used, and forces are applied for **all** particle pairs
    /// whose separation r < 2^(1/6)·σ.
    void computeRepulsiveForces(ParticleContainer& container);

private:
    double epsilon = 1.0;  ///< Depth of the potential well (ε)
    double sigma = 1.0;    ///< Finite distance at which the potential is zero (σ)

};

#endif //PSEMOLDYN_GROUPA_LENNARDJONESFORCECALCULATOR_H

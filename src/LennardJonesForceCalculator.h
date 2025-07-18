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
 * @brief Cubic switching function S(r²).
 *
 * Transitions smoothly from 1 at r ≤ rl to 0 at r ≥ rc.
 * @param r2  Squared inter‐particle distance.
 * @param rl  Begin smoothing at r = rl.
 * @param rc  Cut off at r = rc.
 * @return    The switch value S∈[0,1].
 */
double Smoothing(double r2, double rl, double rc);

/**
 * @brief Radial derivative dS/dr of the cubic switch.
 * @param r   Inter‐particle distance.
 * @param r2  Squared inter‐particle distance.
 * @param rl  Begin smoothing at r = rl.
 * @param rc  Cut off at r = rc.
 * @return    dS/dr.
 */
double dSdr(double r, double r2, double rl, double rc);

/**
 * @brief Magnitude of the smoothed LJ force:
 *        F(r) = -d/dr [ U_LJ(r) · S(r) ].
 * @param r      Inter‐particle distance.
 * @param r2     Squared inter‐particle distance.
 * @param eps    LJ well depth ε.
 * @param sigma  LJ zero‐crossing σ.
 * @param rl     Begin smoothing at r = rl.
 * @param rc     Cut off at r = rc.
 * @return       The scalar force magnitude F≥0.
 */
double SmoothedLJForceMag(double r, double r2,
                          double eps, double sigma,
                          double rl, double rc);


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

    /**
     * @brief Compute smoothed Lennard-Jones forces with a cubic switching function.
     *
     * Calculates
     * \f[
     *   U_\text{smooth}(r) = U_\text{LJ}(r)\;S(r)\,,
     *   \quad
     *   F(r) = -\frac{d}{dr}\bigl[\,U_\text{LJ}(r)\,S(r)\bigr],
     * \f]
     * where the switch \f$S(r)\f$ transitions smoothly from 1 at \f$r_l\f$ to 0 at \f$r_c\f$.
     *
     * @param container The ParticleContainer holding all particles.
     * @param eps       Depth of the LJ potential well (ε).
     * @param sigma     Characteristic LJ distance (σ).
     * @param rl        Radius at which smoothing begins.
     * @param rc        Cutoff radius where the potential goes to zero.
     */
    void computeSmoothedLJForces(ParticleContainer& container,
                                 double eps,
                                 double sigma,
                                 double rl,
                                 double rc);

private:
    double epsilon = 1.0;  ///< Depth of the potential well (ε)
    double sigma = 1.0;    ///< Finite distance at which the potential is zero (σ)

};

#endif //PSEMOLDYN_GROUPA_LENNARDJONESFORCECALCULATOR_H

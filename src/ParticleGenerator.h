//
// Created by niko on 22.05.2025.
//

#ifndef MOLECULAR_DYNAMICS_SIMULATION4_CUBOIDGENERATOR_H
#define MOLECULAR_DYNAMICS_SIMULATION4_CUBOIDGENERATOR_H
#pragma once

#include "ParticleContainer.h"
#include <array>

class ParticleGenerator {
public:
    /**
     * @brief Generates a 3D cuboid of particles with Brownian motion perturbation.
     *
     * @param container Reference to the ParticleContainer
     * @param origin Lower-left-front corner of the cuboid
     * @param dimensions Number of particles in x, y, z (N1 × N2 × N3)
     * @param h Distance between particles (grid spacing)
     * @param m Mass of each particle
     * @param velocity Initial velocity vector (base velocity for all)
     * @param thermalVel Standard deviation of thermal velocity (Brownian noise)
     */
    static void generateCuboid(ParticleContainer& container,
                               const std::array<double, 3>& origin,
                               const std::array<int, 3>& dimensions,
                               double h,
                               double m,
                               const std::array<double, 3>& velocity,
                               double thermalVel);
    /**
     * @brief Generates a 2D disc (circular area) of particles with Brownian motion perturbation.
     *
     * @param container Reference to the ParticleContainer
     * @param center Center coordinates of the disc
     * @param h Distance between adjacent particles (grid spacing)
     * @param radius_in_particles Radius of the disc in number of particles (not physical length)
     * @param m Mass of each particle
     * @param baseVelocity Initial velocity vector applied to all particles
     * @param thermalVel Standard deviation of thermal velocity
     */
    static void generateDisc(ParticleContainer& container,
                                     const std::array<double, 3>& center,
                                     double h,
                                     int radius_in_particles,
                                     double m,
                                     const std::array<double, 3>& baseVelocity,
                                     double thermalVel);
};

#endif //MOLECULAR_DYNAMICS_SIMULATION4_CUBOIDGENERATOR_H

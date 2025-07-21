//
// Created by niko on 22.05.2025.
//

#pragma once

#include <array>
#include "ParticleContainer.h"  // Passe diesen Include ggf. an deinen Projektpfad an

class CuboidGenerator {
public:
    /**
     * Generate particles in a 3D cuboid grid and add them to the particle container.
     *
     * @param container Reference to the particle container where particles will be added.
     * @param origin Starting position (lower-left corner) of the cuboid.
     * @param dimensions Number of particles along each dimension (x, y, z).
     * @param h Distance between particles (grid spacing).
     * @param m Mass of each particle.
     * @param baseVelocity Base velocity vector to which thermal velocity is added.
     * @param thermalVel Standard deviation for Maxwell-Boltzmann distributed thermal velocities.
     */
    static void generateCuboid(ParticleContainer& container,
                               const std::array<double, 3>& origin,
                               const std::array<int, 3>& dimensions,
                               double h,
                               double m,
                               const std::array<double, 3>& baseVelocity,
                               double thermalVel,
                               double sigma,
                               double epsilon,
                               int type);
};


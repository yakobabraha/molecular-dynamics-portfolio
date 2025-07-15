// MembraneGenerator.h
#pragma once

#include "ParticleContainer.h"
#include <array>


/// @file MembraneGenerator.h
/// @brief Generates a flexible membrane of bonded particles laid out on a rectangular grid.

/// @class MembraneGenerator
/// @brief Utility for generating a 2D membrane of particles with harmonic neighbor bonds.
///
/// The membrane is constructed as a grid of particles in the x–y plane at a fixed z-coordinate.
/// Each particle is bonded to its four direct neighbors (±x, ±y) and four diagonal neighbors (±x, ±y).
/// Bonds will later be processed by a harmonic force calculator to enforce spring‐like behavior.
class MembraneGenerator {
public:
    /// @brief Generate a rectangular membrane of particles.
    ///
    /// @param container       The ParticleContainer to which new particles will be added.
    /// @param origin          The world‐space coordinates of the grid’s (0,0) corner [x,y,z].
    /// @param width           Number of particles along the x-axis.
    /// @param height          Number of particles along the y-axis.
    /// @param spacing         Rest distance between directly bonded neighbors.
    /// @param mass            Mass to assign to each particle.
    /// @param sigma           Lennard‐Jones σ parameter for repulsive interactions.
    /// @param epsilon         Lennard‐Jones ε parameter for repulsive interactions.
    /// @param type            Integer particle type identifier.
    static void generateMembrane(ParticleContainer& container,
                                 const std::array<double, 3>& origin,
                                 int width,
                                 int height,
                                 double spacing,
                                 double mass,
                                 double sigma,
                                 double epsilon,
                                 int type);
};


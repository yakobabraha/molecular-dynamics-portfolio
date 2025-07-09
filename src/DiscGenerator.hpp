#ifndef DISC_GENERATOR_HPP
#define DISC_GENERATOR_HPP

#include <array>
#include "ParticleContainer.h"

/// @brief Utility class for generating 2D disc-shaped particle arrangements.
class DiscGenerator {
public:
    /**
     * @brief Generates a 2D disc of particles and adds them to the given container.
     *
     * The disc is generated in the xy-plane with a given center and radius. Particles are placed
     * on a square grid with spacing `h` and included only if they lie within the circular radius.
     * Each particle receives a velocity composed of the base velocity and a thermal component.
     *
     * @param container         The particle container to fill.
     * @param center            Center of the disc in 2D (x, y).
     * @param radius            Radius of the disc in number of grid cells (int, not physical units).
     * @param h                 Grid spacing (distance between adjacent particles).
     * @param mass              Mass of each particle.
     * @param velocity          Base velocity vector for particles (vx, vy).
     * @param thermalVelocity   Standard deviation for thermal (random) velocity from Maxwell-Boltzmann distribution.
     * @param sigma             Lennard-Jones parameter σ.
     * @param epsilon           Lennard-Jones parameter ε.
     * @param type              Integer particle type identifier.
     */
    static void generateDisc(ParticleContainer& container,
                             std::array<double, 2> center,
                             int radius,
                             double h,
                             double mass,
                             std::array<double, 2> velocity,
                             double thermalVelocity,
                             double sigma,
                             double epsilon,
                             int type);
};

#endif // DISC_GENERATOR_HPP

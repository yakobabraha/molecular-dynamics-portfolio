#ifndef PARTICLECONTAINER_H
#define PARTICLECONTAINER_H

#include <functional>
#include "Particle.h"
#include "BoundaryCondition.h"

/// @brief Abstract base class for particle containers.
///
/// This class defines the interface for different container implementations,
/// such as direct sum or grid-based containers. It provides methods to add
/// particles, access them, and apply operations like pairwise iteration.
class ParticleContainer {
public:
    virtual ~ParticleContainer() = default;

    /// @brief Add a particle to the container.
    /// @param p The particle to add.
    virtual void addParticle(const Particle& p) = 0;

    /// @brief Create and add a particle directly using parameters.
    /// @param x Position of the particle.
    /// @param v Velocity of the particle.
    /// @param m Mass of the particle.
    /// @param type Particle type ID.
    /// @param sigma Lennard-Jones parameter σ.
    /// @param epsilon Lennard-Jones parameter ε.
    /// @param state State of the particle (0 = normal, 1 = halo, etc.).
    virtual Particle& emplaceParticle(std::array<double, 3> x, std::array<double, 3> v,
                                 double m, int type, double sigma, double epsilon, int state) = 0;

    /// @brief Get the number of particles currently stored.
    /// @return The number of particles.
    [[nodiscard]]
    virtual size_t getParticleNum() const = 0;

    /// @brief Update container state based on boundary conditions.
    ///
    /// This is typically used for applying periodic or reflective boundary logic,
    /// and might also move particles to halo regions.
    ///
    /// @param left_bc   Boundary condition on the left (x-) face.
    /// @param right_bc  Boundary condition on the right (x+) face.
    /// @param bottom_bc Boundary condition on the bottom (y-) face.
    /// @param top_bc    Boundary condition on the top (y+) face.
    /// @param front_bc  Boundary condition on the bottom (z+) face.
    /// @param back_bc   Boundary condition on the top (z-) face.
    virtual void updateContainer(BoundaryCondition left_bc, BoundaryCondition right_bc,
                                 BoundaryCondition bottom_bc, BoundaryCondition top_bc,
                                    BoundaryCondition front_bc, BoundaryCondition back_bc) = 0;

    /// @brief Delete all halo particles from the container.
    virtual void deleteHaloParticles() = 0;

    /// @brief Apply a function to each particle.
    ///
    /// @param f            A function taking a Particle&.
    /// @param only_normal  If true, skip halo particles.
    virtual void forEachParticle(const std::function<void(Particle&)>& f,
                                 bool only_normal = false) = 0;

    /// @brief Apply a force function to every unique pair of particles.
    ///
    /// @param f A function taking two Particle& references returning the force.
    /// @param parallelStrategy parallelizing strategy 0 = serial, 1 = buffer, 2 = lock
    virtual void forEachParticlePair(const std::function<std::array<double, 3>(Particle&, Particle&)>& f) = 0;
};

#endif // PARTICLECONTAINER_H

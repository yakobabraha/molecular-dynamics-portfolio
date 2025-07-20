//
// Created by yakob on 04.06.2025.
//

#pragma once

#include "ParticleContainer.h"

/// @brief A simple particle container that stores all particles in a single flat vector.
///
/// This class implements the direct sum method, meaning all pairwise interactions are computed
/// without spatial decomposition. Suitable for small particle counts due to O(n²) complexity.
class DirectSumContainer : public ParticleContainer {
private:
    /// Internal storage of particles.
    std::vector<Particle> particles;
    int parallel_strategy;
public:
    DirectSumContainer() = default;
    ~DirectSumContainer() override = default;

    /// @copydoc ParticleContainer::addParticle
    void addParticle(const Particle& p) override;

    /// @copydoc ParticleContainer::emplaceParticle
    Particle& emplaceParticle(std::array<double, 3> x, std::array<double, 3> v,
                         double m, int type, double sigma, double epsilon, int state) override;

    /// @copydoc ParticleContainer::getParticleNum
    [[nodiscard]]
    size_t getParticleNum() const override;

    /// @brief Get a reference to the internal vector of particles.
    /// @return Reference to particle vector.
    std::vector<Particle>& getParticles();

    /// @brief Get a const reference to the internal vector of particles.
    /// @return Const reference to particle vector.
    const std::vector<Particle>& getParticles() const;

    /// @brief Returns an iterator to the beginning of the particle list.
    /// @return Iterator to first particle.
    std::vector<Particle>::iterator begin();

    /// @brief Returns an iterator to the end of the particle list.
    /// @return Iterator past the last particle.
    std::vector<Particle>::iterator end();

    /// @copydoc ParticleContainer::updateContainer
    void updateContainer(BoundaryCondition left_bc, BoundaryCondition right_bc,
                         BoundaryCondition bottom_bc, BoundaryCondition top_bc,
                         BoundaryCondition front_bc, BoundaryCondition back_bc) override;

    /// @copydoc ParticleContainer::deleteHaloParticles
    void deleteHaloParticles() override;

    /// @copydoc ParticleContainer::forEachParticle
    void forEachParticle(const std::function<void(Particle&)>& f,
                         bool only_normal = false) override;

    /// @copydoc ParticleContainer::forEachParticlePair
    void forEachParticlePair(const std::function<std::array<double, 3>(Particle&, Particle&)>& f) override;
};

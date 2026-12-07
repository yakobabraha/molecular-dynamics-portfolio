//
// Created by yakob on 04.06.2025.
//

#include "DirectSumContainer.h"
/**
 * @brief add particle to container
 * @return void
 */
void DirectSumContainer::addParticle(const Particle& p) {
    particles.push_back(p);
}
/**
 * @brief emplace a particle in container
 * @return void
 */
Particle& DirectSumContainer::emplaceParticle(std::array<double,3> x, std::array<double,3> v, double m, int type, double sigma, double epsilon, int state) {
    particles.emplace_back(x, v, m, sigma, epsilon, type, state);
    return particles.back();
}
/*
 *@return number of particles
 */
size_t DirectSumContainer::getParticleNum() const
{
    return particles.size();
}

/**
 * @return particles
 */
std::vector<Particle>& DirectSumContainer::getParticles() {
    return particles;
}
/**
 * @return particles (const)
 */
const std::vector<Particle>& DirectSumContainer::getParticles() const {
    return particles;
}
/**
 * @return beginning iterator of underlying particles
 */
std::vector<Particle>::iterator DirectSumContainer::begin() {
    return particles.begin();
}
/**
 * @return ending iterator of underlying particles
 */
std::vector<Particle>::iterator DirectSumContainer::end() {
    return particles.end();
}
/**
 * @brief does nothing here because there are no cells (but updateContainer important for linkedCellContainer)
 */
void DirectSumContainer::updateContainer(BoundaryCondition left_bc, BoundaryCondition right_bc,
        BoundaryCondition bottom_bc, BoundaryCondition top_bc,
        BoundaryCondition front_bc, BoundaryCondition back_bc){}
/**
 * @brief does nothing here because there is no domain (but important for linkedCellContainer)
 */
void DirectSumContainer::deleteHaloParticles(){}
/**
 * @brief applies given function to all particles
*/
void DirectSumContainer::forEachParticle(const std::function<void(Particle&)>& f, bool only_normal)
{
    for (Particle& p : particles) {
        if (!only_normal || p.getState() == 0) {
            f(p);
        }
    }
}


/// @copydoc ParticleContainer::forEachParticlePair
void DirectSumContainer::forEachParticlePair(const std::function<std::array<double, 3>(Particle&, Particle&)>& f) {
    for (size_t i = 0; i < particles.size(); ++i) {
        for (size_t j = i + 1; j < particles.size(); ++j) {
            auto force = f(particles[i], particles[j]);
            for (int d = 0; d < 3; d++) {
                particles[i].getF()[d] += force[d];
                particles[j].getF()[d] -= force[d];
            }
        }
    }
}
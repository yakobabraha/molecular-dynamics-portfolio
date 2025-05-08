#include "ParticleContainer.h"
/**
 * @brief add particle to container
 * @return void
 */
void ParticleContainer::addParticle(const Particle& p) {
    particles.push_back(p);
}
/**
 * @brief emplace a particle in container
 * @return void
 */
void ParticleContainer::emplaceParticle(std::array<double,3> x, std::array<double,3> v, double m, int type) {
    particles.emplace_back(x, v, m, type);
}
/**
 * @return particles
 */
std::vector<Particle>& ParticleContainer::getParticles() {
    return particles;
}
/**
 * @return particles (const)
 */
const std::vector<Particle>& ParticleContainer::getParticles() const {
    return particles;
}
/**
 * @return beginning iterator of underlying particles
 */
std::vector<Particle>::iterator ParticleContainer::begin() {
    return particles.begin();
}
/**
 * @return ending iterator of underlying particles
 */
std::vector<Particle>::iterator ParticleContainer::end() {
    return particles.end();
}

/**
 * @brief applies given function to all particle pairs
 */
void ParticleContainer::forEachParticlePair(const std::function<void(Particle&, Particle&)>& f) {
    for (size_t i = 0; i < particles.size(); ++i) {
        for (size_t j = i + 1; j < particles.size(); ++j) {
            f(particles[i], particles[j]);
        }
    }
}

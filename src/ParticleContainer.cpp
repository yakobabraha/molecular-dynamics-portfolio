#include "ParticleContainer.h"

void ParticleContainer::addParticle(const Particle& p) {
    particles.push_back(p);
}

void ParticleContainer::emplaceParticle(std::array<double,3> x, std::array<double,3> v, double m, int type) {
    particles.emplace_back(x, v, m, type);
}

std::vector<Particle>& ParticleContainer::getParticles() {
    return particles;
}

const std::vector<Particle>& ParticleContainer::getParticles() const {
    return particles;
}

std::vector<Particle>::iterator ParticleContainer::begin() {
    return particles.begin();
}

std::vector<Particle>::iterator ParticleContainer::end() {
    return particles.end();
}


void ParticleContainer::forEachParticlePair(const std::function<void(Particle&, Particle&)>& f) {
    for (size_t i = 0; i < particles.size(); ++i) {
        for (size_t j = i + 1; j < particles.size(); ++j) {
            f(particles[i], particles[j]);
        }
    }
}

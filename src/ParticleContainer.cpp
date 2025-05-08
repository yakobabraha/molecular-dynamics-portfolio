#include "ParticleContainer.h"

void ParticleContainer::addParticle(const Particle& p) {
    particles.push_back(p);
}

std::list<Particle>::iterator ParticleContainer::begin() {
    return particles.begin();
}

std::list<Particle>::iterator ParticleContainer::end() {
    return particles.end();
}

std::list<Particle>::const_iterator ParticleContainer::begin() const {
    return particles.begin();
}

std::list<Particle>::const_iterator ParticleContainer::end() const {
    return particles.end();
}

std::list<Particle>& ParticleContainer::getParticles() {
    return particles;
}

/*
void ParticleContainer::forEachParticlePair(const std::function<void(Particle&, Particle&)>& f) {
    for (auto it1 = particles.begin(); it1 != particles.end(); ++it1) {
        for (auto it2 = std::next(it1); it2 != particles.end(); ++it2) {
            f(*it1, *it2);
        }
    }
}
*/
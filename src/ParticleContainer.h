#ifndef PARTICLECONTAINER_H
#define PARTICLECONTAINER_H

#include <list>
#include <functional>
#include "Particle.h"

class ParticleContainer {
private:
    std::list<Particle> particles;

public:
    ParticleContainer() = default;
    ~ParticleContainer() = default;

    // Add a particle
    void addParticle(const Particle& p);

    // Iteration support
    std::list<Particle>::iterator begin();
    std::list<Particle>::iterator end();
    std::list<Particle>::const_iterator begin() const;
    std::list<Particle>::const_iterator end() const;

    // Direct access (if needed)
    std::list<Particle>& getParticles();

    // Loop over all unique unordered particle pairs
    void forEachParticlePair(const std::function<void(Particle&, Particle&)>& f);
};

#endif // PARTICLECONTAINER_H
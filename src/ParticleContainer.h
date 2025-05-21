#ifndef PARTICLECONTAINER_H
#define PARTICLECONTAINER_H

#include <vector>
#include <functional>
#include "Particle.h"

class ParticleContainer {
private:
    std::vector<Particle> particles;

public:
    ParticleContainer() = default;
    ~ParticleContainer() = default;

    void addParticle(const Particle& p);
    void emplaceParticle(std::array<double,3> x, std::array<double,3> v, double m, int type);

    std::vector<Particle>& getParticles();
    const std::vector<Particle>& getParticles() const;
    std::vector<Particle>::iterator begin();
    std::vector<Particle>::iterator end();

    void forEachParticlePair(const std::function<void(Particle&, Particle&)>& f);
};

#endif // PARTICLECONTAINER_H
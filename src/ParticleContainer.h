#ifndef PARTICLECONTAINER_H
#define PARTICLECONTAINER_H

#include <vector>
#include <functional>
#include "Particle.h"

class ParticleContainer {
public:
    virtual ~ParticleContainer() = default;

    virtual void addParticle(const Particle& p) = 0;
    virtual void emplaceParticle(std::array<double,3> x, std::array<double,3> v, double m, int type) = 0;

    [[nodiscard]]
    virtual size_t getParticleNum() const = 0;

    virtual void updateContainer(bool is_outflow_cond) = 0;

    virtual void forEachParticle(const std::function<void(Particle&)>& f) = 0;
    virtual void forEachParticlePair(const std::function<void(Particle&, Particle&)>& f) = 0;
};

#endif // PARTICLECONTAINER_H
#ifndef PARTICLECONTAINER_H
#define PARTICLECONTAINER_H

#include <vector>
#include <functional>
#include "Particle.h"
#include "BoundaryCondition.h"

class ParticleContainer {
public:
    virtual ~ParticleContainer() = default;

    virtual void addParticle(const Particle& p) = 0;
    virtual void emplaceParticle(std::array<double,3> x, std::array<double,3> v, double m, int type, double sigma, double epsilon, int state) = 0;

    [[nodiscard]]
    virtual size_t getParticleNum() const = 0;

    virtual void updateContainer(BoundaryCondition left_bc, BoundaryCondition right_bc,
        BoundaryCondition bottom_bc, BoundaryCondition top_bc) = 0;
    virtual void deleteHaloParticles() = 0;

    virtual void forEachParticle(const std::function<void(Particle&)>& f, bool only_normal = false) = 0;
    virtual void forEachParticlePair(const std::function<void(Particle&, Particle&)>& f) = 0;
};

#endif // PARTICLECONTAINER_H
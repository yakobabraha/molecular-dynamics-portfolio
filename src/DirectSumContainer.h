//
// Created by yakob on 04.06.2025.
//

#pragma once
#include "ParticleContainer.h"

class DirectSumContainer final : public ParticleContainer{
private:
    std::vector<Particle>  particles;
public:
    DirectSumContainer() = default;
    ~DirectSumContainer() override = default;

    void addParticle(const Particle& p) override;
    void emplaceParticle(std::array<double,3> x, std::array<double,3> v, double m, int type) override;

    std::vector<Particle>& getParticles() override;
    const std::vector<Particle>& getParticles() const override;

    std::vector<Particle>::iterator begin() override;
    std::vector<Particle>::iterator end() override;

    void forEachParticlePair(const std::function<void(Particle&, Particle&)>& f) override;
};





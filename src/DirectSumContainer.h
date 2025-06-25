//
// Created by yakob on 04.06.2025.
//

#pragma once
#include "ParticleContainer.h"

class DirectSumContainer : public ParticleContainer{
private:
    std::vector<Particle>  particles;
public:
    DirectSumContainer() = default;
    ~DirectSumContainer() override = default;

    void addParticle(const Particle& p) override;
    void emplaceParticle(std::array<double,3> x, std::array<double,3> v, double m, int type, double sigma, double epsilon, int state) override;

    size_t getParticleNum() const override;

    std::vector<Particle>& getParticles();
    const std::vector<Particle>& getParticles() const;

    std::vector<Particle>::iterator begin();
    std::vector<Particle>::iterator end();

    void updateContainer(bool is_left_reflective, bool is_right_reflective,
    bool is_bottom_reflective, bool is_top_reflective) override;
    void deleteHaloParticles() override;

    void forEachParticle(const std::function<void(Particle&)>& f) override;
    void forEachParticlePair(const std::function<void(Particle&, Particle&)>& f) override;
};





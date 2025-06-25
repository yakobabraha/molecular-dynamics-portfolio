//
// Created by yakob on 04.06.2025.
//

#pragma once
#include "ParticleContainer.h"

class LinkedCellContainer : public ParticleContainer{
private:
    std::vector<std::vector<Particle>> cells;
    std::array<double, 3> domain_size;
    std::array<size_t, 2> num_cells;
    std::array<double, 2> cell_size;
    size_t num_particles;
    double cutoff;

    [[nodiscard]]
    size_t getCellIndex(size_t x, size_t y) const;
    [[nodiscard]]
    size_t getCellIndexForPosition(const std::array<double, 3>& pos) const;
    void updateCells();
    void createGhostParticles(bool is_left_reflective, bool is_right_reflective,
    bool is_bottom_reflective, bool is_top_reflective);
public:
    LinkedCellContainer(std::array<double, 3> domain_size, double cutoff);
    ~LinkedCellContainer() override = default;

    void addParticle(const Particle& p) override;
    void emplaceParticle(std::array<double,3> x, std::array<double,3> v, double m, int type, double sigma, double epsilon, int state) override;

    [[nodiscard]]
    size_t getParticleNum() const override;

    void updateContainer(bool is_left_reflective, bool is_right_reflective,
    bool is_bottom_reflective, bool is_top_reflective) override;
    void deleteHaloParticles() override;

    void forEachParticle(const std::function<void(Particle&)>& f) override;
    void forEachParticlePair(const std::function<void(Particle&, Particle&)>& f) override;
};










//
// Created by yakob on 04.06.2025.
//

#pragma once
#include "ParticleContainer.h"

#ifdef _OPENMP
#include <omp.h>
#endif

class LinkedCellContainer : public ParticleContainer{
private:
    std::vector<std::vector<Particle>> cells;
    std::array<double, 3> domain_size;
    std::array<size_t, 3> num_cells;
    std::array<double, 3> cell_size;
    size_t num_particles;
    double cutoff;
    int parallel_strategy;

#ifdef _OPENMP
    std::vector<omp_lock_t> cellLocks;
#endif

    [[nodiscard]]
    size_t getCellIndex(size_t x, size_t y, size_t z) const;
    [[nodiscard]]
    size_t getCellIndexForPosition(const std::array<double, 3>& pos) const;
    void updateCells(const std::array<BoundaryCondition, 3>& lower, const std::array<BoundaryCondition, 3>& upper);
    void createGhostParticles(BoundaryCondition left_bc, BoundaryCondition right_bc,
    BoundaryCondition bottom_bc, BoundaryCondition top_bc, BoundaryCondition front_bc,
    BoundaryCondition back_bc);
public:
    LinkedCellContainer(std::array<double, 3> domain_size, double cutoff, int parallel_strategy);
    ~LinkedCellContainer() override = default;

    void addParticle(const Particle& p) override;
    Particle& emplaceParticle(std::array<double,3> x, std::array<double,3> v, double m, int type, double sigma, double epsilon, int state) override;

    [[nodiscard]]
    size_t getParticleNum() const override;

    void updateContainer(BoundaryCondition left_bc, BoundaryCondition right_bc,
        BoundaryCondition bottom_bc, BoundaryCondition top_bc, BoundaryCondition front_bc,
        BoundaryCondition back_bc) override;
    void deleteHaloParticles() override;

    void forEachParticle(const std::function<void(Particle&)>& f, bool only_normal = false) override;
    void forEachParticlePair(const std::function<std::array<double, 3>(Particle&, Particle&)>& f) override;
};










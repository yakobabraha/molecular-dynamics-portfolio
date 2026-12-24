//
// Created by yakob on 04.06.2025.
//
#include "LinkedCellContainer.h"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <spdlog/spdlog.h>
#include <spdlog/sinks/stdout_color_sinks.h>

#ifdef _OPENMP
#include <omp.h>
#endif

LinkedCellContainer::LinkedCellContainer(std::array<double, 3> domain_size, double cutoff, int parallel_strategy)
    : domain_size(domain_size), cutoff(cutoff), parallel_strategy(parallel_strategy){
    num_particles = 0;
    if (!std::isfinite(cutoff) || cutoff <= 0.0) {
        throw std::invalid_argument("Cutoff radius must be positive and finite.");
    }

    for (std::size_t axis = 0; axis < domain_size.size(); ++axis) {
        const double length = domain_size[axis];
        const double count = std::floor(length / cutoff);
        if (!std::isfinite(length) || length <= 0.0 ||
            count > std::numeric_limits<int>::max() - 2) {
            throw std::invalid_argument("Invalid domain dimensions for the cutoff radius.");
        }

        // A thin domain still needs one interior cell along each axis.
        const auto interior_cells = static_cast<std::size_t>(std::max(1.0, count));
        cell_size[axis] = length / interior_cells;
        num_cells[axis] = interior_cells + 2;
    }
    if (num_cells[2] > cells.max_size() / num_cells[0] / num_cells[1]) {
        throw std::length_error("Linked-cell grid is too large.");
    }
    cells.resize(num_cells[0] * num_cells[1] * num_cells[2]);

    if (parallel_strategy > 0) {
#ifdef _OPENMP
        if (parallel_strategy == 2 && cellLocks.empty()) {
            cellLocks.resize(cells.size());
            for (auto& lock : cellLocks) {
                omp_init_lock(&lock);
            }
        }
    SPDLOG_INFO("Number of threads: {}", omp_get_max_threads());
#endif
    }
}

size_t LinkedCellContainer::getCellIndex(size_t x, size_t y, size_t z) const {
    return z * num_cells[0] * num_cells[1] + y * num_cells[0] + x;
}

size_t LinkedCellContainer::getCellIndexForPosition(const std::array<double, 3>& pos) const {
    int cell_x = static_cast<int>(std::floor(pos[0] / cell_size[0])) + 1; // +1 because of halo layer
    int cell_y = static_cast<int>(std::floor(pos[1] / cell_size[1])) + 1; // floor for ghost particles in negative position
	int cell_z = static_cast<int>(std::floor(pos[2] / cell_size[2])) + 1;

    if (cell_x < 0 || cell_x >= static_cast<int>(num_cells[0]) ||
        cell_y < 0 || cell_y >= static_cast<int>(num_cells[1]) ||
		cell_z < 0 || cell_z >= static_cast<int>(num_cells[2])) {
        SPDLOG_DEBUG("Particle out of bounds at position: ({}, {}, {}) and cellIndex: ({}, {})",
             pos[0], pos[1], pos[2], cell_x, cell_y);
        throw std::out_of_range("Given particle outside domain.");
        }
    return getCellIndex(static_cast<size_t>(cell_x), static_cast<size_t>(cell_y), static_cast<size_t>(cell_z));
}
/**
 * @brief add particle to container
 * @return void
 */
void LinkedCellContainer::addParticle(const Particle& p) {
    const size_t index = getCellIndexForPosition(p.getX());
    cells[index].push_back(p);
    if (p.getState() == 0) num_particles++;
}
/**
 * @brief emplace a particle in container
 * @return void
 */
Particle& LinkedCellContainer::emplaceParticle(std::array<double,3> x, std::array<double,3> v, double m, int type, double sigma, double epsilon, int state) {
    const size_t index = getCellIndexForPosition(x);
    cells[index].emplace_back(x, v, m, sigma, epsilon, type, state);
    if (state == 0) num_particles++;
    return cells[index].back();
}
/**
 * @return Number of Normal Particles
 */
size_t LinkedCellContainer::getParticleNum() const
{
    return num_particles;
}

/**
 * @brief Updates the container by reassigning particles to their correct cells and handling boundaries.
 *
 * This method performs three key tasks in order:
 * 1. Moves all particles to their correct cells based on their current positions.
 * 2. Deletes outdated halo (ghost) particles from previous time steps.
 * 3. Creates new ghost particles based on the specified boundary conditions, enabling correct force computation near domain edges.
 *
 * @param left_bc   Boundary condition on the left (x-) side.
 * @param right_bc  Boundary condition on the right (x+) side.
 * @param bottom_bc Boundary condition on the bottom (y-) side.
 * @param top_bc    Boundary condition on the top (y+) side.
 * @param front_bc  Boundary condition on the top (z+) side.
 * @param back_bc   Boundary condition on the top (z+) side.
 */
void LinkedCellContainer::updateContainer(BoundaryCondition left_bc, BoundaryCondition right_bc,
        BoundaryCondition bottom_bc, BoundaryCondition top_bc, BoundaryCondition front_bc, BoundaryCondition back_bc)
{
    updateCells({left_bc, bottom_bc, back_bc}, {right_bc, top_bc, front_bc});
    deleteHaloParticles();
    createGhostParticles(left_bc, right_bc, bottom_bc, top_bc, front_bc, back_bc);
}

/**
 * @brief Move particles into right Cells and delete particles outside of halo
 */
void LinkedCellContainer::updateCells(const std::array<BoundaryCondition, 3>& lower,
                                      const std::array<BoundaryCondition, 3>& upper) {
    num_particles = 0;
    std::vector<Particle> allParticles;
    for (auto& cell : cells) {
        for (auto& p : cell) {
            if (p.getState() == 0) allParticles.push_back(std::move(p));
        }
        cell.clear();
    }

    for (auto& p : allParticles) {
        auto& position = p.getX();
        bool outside = false;
        for (int d = 0; d < 3; ++d) {
            const double length = domain_size[d];
            if (!std::isfinite(position[d])) {
                outside = true;
                break;
            }
            if (position[d] >= 0.0 && position[d] < length) continue;
            const auto boundary = position[d] < 0.0 ? lower[d] : upper[d];
            if (boundary != BoundaryCondition::Periodic) {
                outside = true;
                break;
            }
            // Wrap even when a time step crosses more than one domain length.
            position[d] = std::fmod(position[d], length);
            if (position[d] < 0.0) position[d] += length;
            if (position[d] >= length) position[d] = 0.0;
        }
        if (outside) continue;
        cells[getCellIndexForPosition(position)].push_back(std::move(p));
        ++num_particles;
    }
}

/**
 * @brief creates new ghost particles with state 1 (for reflection or periodic)
 */
void LinkedCellContainer::createGhostParticles( BoundaryCondition left_bc, BoundaryCondition right_bc,
        										BoundaryCondition bottom_bc, BoundaryCondition top_bc,
												BoundaryCondition front_bc, BoundaryCondition back_bc) {
    // old ghost particles already removed in deleteHaloParticles()

    const size_t max_x = num_cells[0] - 2;
    const size_t max_y = num_cells[1] - 2;
    const size_t max_z = num_cells[2] - 2;
    // Ghosts in x direction
    for (size_t z = 1; z < num_cells[2] - 1; ++z) {
        for (size_t y = 1; y < num_cells[1] - 1; ++y) {
            if (left_bc == BoundaryCondition::Reflecting) {
                for (const Particle& p : cells[getCellIndex(1, y, z)]) {
                    auto x = p.getX(); x[0] = -x[0];
                    cells[getCellIndex(0, y, z)].emplace_back(x, p.getV(), p.getM(), p.getSigma(), p.getEpsilon(), p.getType(), 1);
                }
            }
            if (right_bc == BoundaryCondition::Reflecting) {
                for (const Particle& p : cells[getCellIndex(max_x, y, z)]) {
                    auto x = p.getX(); x[0] = 2 * domain_size[0] - x[0];
                    cells[getCellIndex(max_x + 1, y, z)].emplace_back(x, p.getV(), p.getM(), p.getSigma(), p.getEpsilon(), p.getType(), 1);
                }
            }
            if (left_bc == BoundaryCondition::Periodic) {
                for (const Particle& p : cells[getCellIndex(1, y, z)]) {
                    auto x = p.getX(); x[0] += domain_size[0];
                    cells[getCellIndex(max_x + 1, y, z)].emplace_back(x, p.getV(), p.getM(), p.getSigma(), p.getEpsilon(), p.getType(), 2);
                }
            }
            if (right_bc == BoundaryCondition::Periodic) {
                for (const Particle& p : cells[getCellIndex(max_x, y, z)]) {
                    auto x = p.getX(); x[0] -= domain_size[0];
                    cells[getCellIndex(0, y, z)].emplace_back(x, p.getV(), p.getM(), p.getSigma(), p.getEpsilon(), p.getType(), 2);
                }
            }
        }
    }

    // Ghosts in y direction
    for (size_t z = 1; z < num_cells[2] - 1; ++z) {
        for (size_t x = 1; x < num_cells[0] - 1; ++x) {
            if (bottom_bc == BoundaryCondition::Reflecting) {
                for (const Particle& p : cells[getCellIndex(x, 1, z)]) {
                    auto x_pos = p.getX(); x_pos[1] = -x_pos[1];
                    cells[getCellIndex(x, 0, z)].emplace_back(x_pos, p.getV(), p.getM(), p.getSigma(), p.getEpsilon(), p.getType(), 1);
                }
            }
            if (top_bc == BoundaryCondition::Reflecting) {
                for (const Particle& p : cells[getCellIndex(x, max_y, z)]) {
                    auto x_pos = p.getX(); x_pos[1] = 2 * domain_size[1] - x_pos[1];
                    cells[getCellIndex(x, max_y + 1, z)].emplace_back(x_pos, p.getV(), p.getM(), p.getSigma(), p.getEpsilon(), p.getType(), 1);
                }
            }
            if (bottom_bc == BoundaryCondition::Periodic) {
                for (const Particle& p : cells[getCellIndex(x, 1, z)]) {
                    auto x_pos = p.getX(); x_pos[1] += domain_size[1];
                    cells[getCellIndex(x, max_y + 1, z)].emplace_back(x_pos, p.getV(), p.getM(), p.getSigma(), p.getEpsilon(), p.getType(), 2);
                }
            }
            if (top_bc == BoundaryCondition::Periodic) {
                for (const Particle& p : cells[getCellIndex(x, max_y, z)]) {
                    auto x_pos = p.getX(); x_pos[1] -= domain_size[1];
                    cells[getCellIndex(x, 0, z)].emplace_back(x_pos, p.getV(), p.getM(), p.getSigma(), p.getEpsilon(), p.getType(), 2);
                }
            }
        }
    }
    // Ghosts in z direction
    for (size_t y = 1; y < num_cells[1] - 1; ++y) {
        for (size_t x = 1; x < num_cells[0] - 1; ++x) {
            if (back_bc == BoundaryCondition::Reflecting) {
                for (const Particle& p : cells[getCellIndex(x, y, 1)]) {
                    auto x_pos = p.getX();
                    x_pos[2] = -x_pos[2]; // Spiegelung z
                    cells[getCellIndex(x, y, 0)].emplace_back(x_pos, p.getV(), p.getM(), p.getSigma(), p.getEpsilon(), p.getType(), 1);
                }
            }
            if (back_bc == BoundaryCondition::Periodic) {
                for (const Particle& p : cells[getCellIndex(x, y, 1)]) {
                    auto x_pos = p.getX();
                    x_pos[2] += domain_size[2];
                    cells[getCellIndex(x, y, num_cells[2] - 1)].emplace_back(x_pos, p.getV(), p.getM(), p.getSigma(), p.getEpsilon(), p.getType(), 2);
                }
            }
            // Front (z = num_cells[2] - 1)
            if (front_bc == BoundaryCondition::Reflecting) {
                for (const Particle& p : cells[getCellIndex(x, y, num_cells[2] - 2)]) {
                    auto x_pos = p.getX();
                    x_pos[2] = 2 * domain_size[2] - x_pos[2]; // Spiegelung z
                    cells[getCellIndex(x, y, num_cells[2] - 1)].emplace_back(x_pos, p.getV(), p.getM(), p.getSigma(), p.getEpsilon(), p.getType(), 1);
                }
            }
            if (front_bc == BoundaryCondition::Periodic) {
                for (const Particle& p : cells[getCellIndex(x, y, num_cells[2] - 2)]) {
                    auto x_pos = p.getX();
                    x_pos[2] -= domain_size[2];
                    cells[getCellIndex(x, y, 0)].emplace_back(x_pos, p.getV(), p.getM(), p.getSigma(), p.getEpsilon(), p.getType(), 2);
                }
            }
        }
    }
    auto mirror = [&](size_t x, size_t y, size_t z, double dx, double dy, double dz) {
        for (const Particle& p : cells[getCellIndex(x, y, z)]) {
            auto pos = p.getX();
            pos[0] += dx;
            pos[1] += dy;
            pos[2] += dz;
            cells[getCellIndexForPosition(pos)].emplace_back(pos, p.getV(), p.getM(), p.getSigma(), p.getEpsilon(), p.getType(), 2);
        }
    };

    // More periodic mirroring for edges and corners
    // x-y Edges (z constant)
    if (left_bc == BoundaryCondition::Periodic && bottom_bc == BoundaryCondition::Periodic)
        for (size_t z = 1; z <= max_z; ++z)
            mirror(1, 1, z, +domain_size[0], +domain_size[1], 0);

    if (left_bc == BoundaryCondition::Periodic && top_bc == BoundaryCondition::Periodic)
        for (size_t z = 1; z <= max_z; ++z)
            mirror(1, max_y, z, +domain_size[0], -domain_size[1], 0);

    if (right_bc == BoundaryCondition::Periodic && bottom_bc == BoundaryCondition::Periodic)
        for (size_t z = 1; z <= max_z; ++z)
            mirror(max_x, 1, z, -domain_size[0], +domain_size[1], 0);

    if (right_bc == BoundaryCondition::Periodic && top_bc == BoundaryCondition::Periodic)
        for (size_t z = 1; z <= max_z; ++z)
            mirror(max_x, max_y, z, -domain_size[0], -domain_size[1], 0);

    // x-z edges (y constant)
    if (left_bc == BoundaryCondition::Periodic && back_bc == BoundaryCondition::Periodic)
        for (size_t y = 1; y <= max_y; ++y)
            mirror(1, y, 1, +domain_size[0], 0, +domain_size[2]);

    if (left_bc == BoundaryCondition::Periodic && front_bc == BoundaryCondition::Periodic)
        for (size_t y = 1; y <= max_y; ++y)
            mirror(1, y, max_z, +domain_size[0], 0, -domain_size[2]);

    if (right_bc == BoundaryCondition::Periodic && back_bc == BoundaryCondition::Periodic)
        for (size_t y = 1; y <= max_y; ++y)
            mirror(max_x, y, 1, -domain_size[0], 0, +domain_size[2]);

    if (right_bc == BoundaryCondition::Periodic && front_bc == BoundaryCondition::Periodic)
        for (size_t y = 1; y <= max_y; ++y)
            mirror(max_x, y, max_z, -domain_size[0], 0, -domain_size[2]);

    // y-z edges (x constant)
    if (bottom_bc == BoundaryCondition::Periodic && back_bc == BoundaryCondition::Periodic)
        for (size_t x = 1; x <= max_x; ++x)
            mirror(x, 1, 1, 0, +domain_size[1], +domain_size[2]);

    if (bottom_bc == BoundaryCondition::Periodic && front_bc == BoundaryCondition::Periodic)
        for (size_t x = 1; x <= max_x; ++x)
            mirror(x, 1, max_z, 0, +domain_size[1], -domain_size[2]);

    if (top_bc == BoundaryCondition::Periodic && back_bc == BoundaryCondition::Periodic)
        for (size_t x = 1; x <= max_x; ++x)
            mirror(x, max_y, 1, 0, -domain_size[1], +domain_size[2]);

    if (top_bc == BoundaryCondition::Periodic && front_bc == BoundaryCondition::Periodic)
        for (size_t x = 1; x <= max_x; ++x)
            mirror(x, max_y, max_z, 0, -domain_size[1], -domain_size[2]);

    //corners
    if (left_bc == BoundaryCondition::Periodic && bottom_bc == BoundaryCondition::Periodic && back_bc == BoundaryCondition::Periodic)
        mirror(1, 1, 1, +domain_size[0], +domain_size[1], +domain_size[2]);

    if (left_bc == BoundaryCondition::Periodic && bottom_bc == BoundaryCondition::Periodic && front_bc == BoundaryCondition::Periodic)
        mirror(1, 1, max_z, +domain_size[0], +domain_size[1], -domain_size[2]);

    if (left_bc == BoundaryCondition::Periodic && top_bc == BoundaryCondition::Periodic && back_bc == BoundaryCondition::Periodic)
        mirror(1, max_y, 1, +domain_size[0], -domain_size[1], +domain_size[2]);

    if (left_bc == BoundaryCondition::Periodic && top_bc == BoundaryCondition::Periodic && front_bc == BoundaryCondition::Periodic)
        mirror(1, max_y, max_z, +domain_size[0], -domain_size[1], -domain_size[2]);

    if (right_bc == BoundaryCondition::Periodic && bottom_bc == BoundaryCondition::Periodic && back_bc == BoundaryCondition::Periodic)
        mirror(max_x, 1, 1, -domain_size[0], +domain_size[1], +domain_size[2]);

    if (right_bc == BoundaryCondition::Periodic && bottom_bc == BoundaryCondition::Periodic && front_bc == BoundaryCondition::Periodic)
        mirror(max_x, 1, max_z, -domain_size[0], +domain_size[1], -domain_size[2]);

    if (right_bc == BoundaryCondition::Periodic && top_bc == BoundaryCondition::Periodic && back_bc == BoundaryCondition::Periodic)
        mirror(max_x, max_y, 1, -domain_size[0], -domain_size[1], +domain_size[2]);

    if (right_bc == BoundaryCondition::Periodic && top_bc == BoundaryCondition::Periodic && front_bc == BoundaryCondition::Periodic)
        mirror(max_x, max_y, max_z, -domain_size[0], -domain_size[1], -domain_size[2]);

}
/**
 * @brief delete particles in Halo (ghost particles, or particles that flew out)
 */
void LinkedCellContainer::deleteHaloParticles()
{
    for (size_t z = 0; z < num_cells[2]; ++z) {
        for (size_t y = 0; y < num_cells[1]; ++y) { // left and right
            cells[getCellIndex(0, y, z)].clear();
            cells[getCellIndex(num_cells[0] - 1, y, z)].clear();
        }
        for (size_t x = 1; x < num_cells[0] - 1; ++x) { // top and bottom
            cells[getCellIndex(x, 0, z)].clear();
            cells[getCellIndex(x, num_cells[1] - 1, z)].clear();
        }
    }
    for (size_t y = 1; y < num_cells[1] - 1; ++y) { // front and back
        for (size_t x = 1; x < num_cells[0] - 1; ++x) {
            cells[getCellIndex(x, y, 0)].clear();
            cells[getCellIndex(x, y, num_cells[2] - 1)].clear();
        }
    }
}
/**
 * @brief applies given function to all (normal) particles
 * @param  only_normal if only normal particles or also halo particles should be included (default false)
 */
void LinkedCellContainer::forEachParticle(const std::function<void(Particle&)>& f, bool only_normal)
{
    size_t x0 = only_normal ? 1 : 0;
    size_t y0 = only_normal ? 1 : 0;
    size_t z0 = only_normal ? 1 : 0;
    size_t x1 = only_normal ? num_cells[0] - 1 : num_cells[0];
    size_t y1 = only_normal ? num_cells[1] - 1 : num_cells[1];
    size_t z1 = only_normal ? num_cells[2] - 1 : num_cells[2];
    for (size_t z = z0; z < z1; ++z) {
        for (size_t y = y0; y < y1; ++y) {
            for (size_t x = x0; x < x1; ++x) {
                for (auto& p : cells[getCellIndex(x, y, z)]) {
                    f(p);
                }
            }
        }
    }
}

/// @copydoc ParticleContainer::forEachParticlePair
void LinkedCellContainer::forEachParticlePair(
    const std::function<std::array<double, 3>(Particle&, Particle&)>& f
)
{
    // parallel_strategy 0 = serial, 1 = buffer, 2 = lock
    /*
    Neighbors "forward" to avoid double computation: (2D)
    [N] [N] [N]
    [ ] [O] [N]
    [ ] [ ] [ ]
    */
    const std::vector<std::tuple<int, int, int>> neighbors = {
        {1, 0, 0}, {1, 1, 0}, {0, 1, 0}, {-1, 1, 0},
        {0, 0, 1}, {1, 0, 1}, {1, 1, 1}, {0, 1, 1},
        {-1, 1, 1}, {-1, 0, 1}, {-1, -1, 1}, {0, -1, 1}, {1, -1, 1}
    };

    const double cutoffSquared = cutoff * cutoff;
    const auto withinCutoff = [cutoffSquared](const Particle& a, const Particle& b) {
        double distanceSquared = 0.0;
        for (int d = 0; d < 3; ++d) {
            const double delta = a.getX()[d] - b.getX()[d];
            distanceSquared += delta * delta;
        }
        return distanceSquared <= cutoffSquared;
    };

#if defined(_OPENMP)
    int maxThreads = omp_get_max_threads();
#else
    int maxThreads = 1;
#endif
    //Strategy 1: Local buffers
    std::vector<std::unordered_map<Particle*, std::array<double, 3>>> localBuffers(maxThreads);
    // Strategy 2: Cell Locks (initialize in the constructor)


#ifdef _OPENMP
#pragma omp parallel for collapse(3) schedule(dynamic) if(parallel_strategy > 0)
#endif
	for (size_t z = 0; z < num_cells[2]; ++z) {
        for (size_t y = 0; y < num_cells[1]; ++y) {
            for (size_t x = 0; x < num_cells[0]; ++x) {

                int thisIdx = getCellIndex(x, y, z);
                auto& cell = cells[thisIdx];
                if (cell.empty()) continue;
#ifdef _OPENMP
                int tid = omp_get_thread_num();
#else
                int tid = 0;
#endif
                if (parallel_strategy == 2) {
#ifdef _OPENMP
                    omp_set_lock(&cellLocks[thisIdx]);
#endif
                }
				// 1. Pairs in the same cell
                for (size_t i = 0; i < cell.size(); ++i) {
                    for (size_t j = i + 1; j < cell.size(); ++j) {
                        if (!withinCutoff(cell[i], cell[j])) continue;
                        auto force = f(cell[i], cell[j]);
                        for (int d = 0; d < 3; ++d) {
                            if (parallel_strategy == 1) {
                                localBuffers[tid][&cell[i]][d] += force[d];
                                localBuffers[tid][&cell[j]][d] -= force[d];
                            } else {
                                cell[i].getF()[d] += force[d];
                                cell[j].getF()[d] -= force[d];
                            }
                        }
                    }
                }
				//2. Pairs with neighbor cells (only "forward")
                for (auto [dx, dy, dz] : neighbors) {
                    int nx = x + dx, ny = y + dy, nz = z + dz;
                    if (nx < 0 || ny < 0 || nz < 0 ||
                        nx >= static_cast<int>(num_cells[0]) ||
                        ny >= static_cast<int>(num_cells[1]) ||
                        nz >= static_cast<int>(num_cells[2]))
                        continue;

                    int neighborIdx = getCellIndex(nx, ny, nz);
                    auto& neighbor = cells[neighborIdx];

                    if (parallel_strategy == 2) {
#ifdef _OPENMP
                        omp_set_lock(&cellLocks[neighborIdx]);
#endif
                    }
                    for (auto& p1 : cell) {
                        for (auto& p2 : neighbor) {
                            if (!withinCutoff(p1, p2)) continue;
                            auto force = f(p1, p2);
                            for (int d = 0; d < 3; ++d) {
                                if (parallel_strategy == 1) {
                                    localBuffers[tid][&p1][d] += force[d];
                                    localBuffers[tid][&p2][d] -= force[d];
                                } else {
                                    p1.getF()[d] += force[d];
                                    p2.getF()[d] -= force[d];
                                }
                            }
                        }
                    }
                    if (parallel_strategy == 2) {
#ifdef _OPENMP
                        omp_unset_lock(&cellLocks[neighborIdx]);
#endif
                    }
                }
                if (parallel_strategy == 2) {
#ifdef _OPENMP
                    omp_unset_lock(&cellLocks[thisIdx]);
#endif
                }
            }
        }
    }
    // strategy 1: Apply localBuffers
    if (parallel_strategy == 1) {
        for (int tid = 0; tid < maxThreads; ++tid) {
            for (auto& [p, fvec] : localBuffers[tid]) {
                for (int d = 0; d < 3; ++d) {
                    p->getF()[d] += fvec[d];
                }
            }
        }
    }
}

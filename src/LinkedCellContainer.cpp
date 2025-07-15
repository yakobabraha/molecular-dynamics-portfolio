//
// Created by yakob on 04.06.2025.
//
#include "LinkedCellContainer.h"
#include <cmath>
#include <iostream>
#include <stdexcept>
#include <spdlog/spdlog.h>
#include <spdlog/sinks/stdout_color_sinks.h>

LinkedCellContainer::LinkedCellContainer(std::array<double, 3> domain_size, double cutoff)
    : domain_size(domain_size), cutoff(cutoff) {
    num_particles = 0;
    num_cells = {
        num_cells[0] = static_cast<size_t>(std::floor(domain_size[0] / cutoff)),
        num_cells[1] = static_cast<size_t>(std::floor(domain_size[1] / cutoff))
    };
    cell_size = {
        domain_size[0] / num_cells[0],
        domain_size[1] / num_cells[1]
    };
    num_cells[0]+= 2; // add hallo layers
    num_cells[1]+= 2; // add hallo layers in y direction

    if (num_cells[0] == 0 || num_cells[1] == 0) {
        throw std::invalid_argument("Too few cells in one dimension!");
    }

    cells.resize(num_cells[0] * num_cells[1]);
}

size_t LinkedCellContainer::getCellIndex(const size_t x, const size_t y) const {
    return y * num_cells[0] + x;
}

size_t LinkedCellContainer::getCellIndexForPosition(const std::array<double, 3>& pos) const {
    int cell_x = static_cast<int>(std::floor(pos[0] / cell_size[0])) + 1; // +1 because of halo layer
    int cell_y = static_cast<int>(std::floor(pos[1] / cell_size[1])) + 1; // floor for ghost particles in negative position

    if (cell_x < 0 || cell_x >= static_cast<int>(num_cells[0]) ||
        cell_y < 0 || cell_y >= static_cast<int>(num_cells[1])) {
        SPDLOG_DEBUG("Particle out of bounds at position: ({}, {}, {}) and cellIndex: ({}, {})",
             pos[0], pos[1], pos[2], cell_x, cell_y);
        throw std::out_of_range("Given particle outside domain.");
        }
    return getCellIndex(static_cast<size_t>(cell_x), static_cast<size_t>(cell_y));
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
 */
void LinkedCellContainer::updateContainer(BoundaryCondition left_bc, BoundaryCondition right_bc,
        BoundaryCondition bottom_bc, BoundaryCondition top_bc)
{
    updateCells();
    deleteHaloParticles();
    createGhostParticles(left_bc, right_bc, bottom_bc, top_bc);
}

/**
 * @brief Move particles into right Cells and delete particles outside of halo
 */
void LinkedCellContainer::updateCells() {
    num_particles = 0;
    // 1. collect all particles
    std::vector<Particle> allParticles;
    for (auto& cell : cells) {
        for (auto& p : cell) {
            allParticles.push_back(std::move(p));
        }
        cell.clear();
    }

    // 2. put particles into right cells or delete particles outside of halo
    for (auto& p : allParticles) {
        try {
            size_t index = getCellIndexForPosition(p.getX());
            cells[index].push_back(std::move(p));
            if (p.getX()[0] >= 0 && p.getX()[0] < domain_size[0] &&
        p.getX()[1] >= 0 && p.getX()[1] < domain_size[1]) {
                num_particles++;
            }
        } catch (const std::out_of_range& e) {
            // skip this particle
        }
    }
}
/**
 * @brief creates new ghost particles with state 1 (for reflection or periodic)
 */
void LinkedCellContainer::createGhostParticles(BoundaryCondition left_bc, BoundaryCondition right_bc,
        BoundaryCondition bottom_bc, BoundaryCondition top_bc) {
    // old ghost particles already removed in deleteHaloParticles()

    // ghost particles on the left and on the right
    for (size_t y = 1; y < num_cells[1] - 1; ++y) {
        if (left_bc == BoundaryCondition::Reflecting)
        {
            for (const Particle& p : cells[getCellIndex(1, y)]) {
                std::array<double,3> x = p.getX();
                x[0] = -x[0];  // Mirroring on the left wall
                cells[getCellIndex(0, y)].emplace_back(x, p.getV(), p.getM(), p.getSigma(), p.getEpsilon(), p.getType(), 1);
            }
        }
        if (right_bc == BoundaryCondition::Reflecting)
        {
            for (const Particle& p : cells[getCellIndex(num_cells[0] - 2, y)]) {
                std::array<double,3> x = p.getX();
                x[0] = 2 * domain_size[0] - x[0]; // Mirroring on the right Wall
                cells[getCellIndex(num_cells[0] - 1, y)].emplace_back(x, p.getV(), p.getM(), p.getSigma(), p.getEpsilon(), p.getType(), 1);
            }
        }
        // Periodic: LEFT -> RIGHT Halo
        if (left_bc == BoundaryCondition::Periodic) {
            for (const Particle& p : cells[getCellIndex(1, y)]) {
               auto x = p.getX();
                x[0] += domain_size[0];  // mirrored position
                cells[getCellIndex(num_cells[0] - 1, y)].emplace_back(x, p.getV(), p.getM(), p.getSigma(), p.getEpsilon(), p.getType(), 2);
            }
        }

        // Periodic: RIGHT -> LEFT Halo
        if (right_bc == BoundaryCondition::Periodic) {
            for (const Particle& p : cells[getCellIndex(num_cells[0] - 2, y)]) {
                auto x = p.getX();
                x[0] -= domain_size[0]; // mirrored position
                cells[getCellIndex(0, y)].emplace_back(x, p.getV(), p.getM(), p.getSigma(), p.getEpsilon(), p.getType(), 2);
            }
        }
    }

    // ghost particles for top and bottom edge
    for (size_t x = 1; x < num_cells[0] - 1; ++x) {
        if (bottom_bc == BoundaryCondition::Reflecting)
        {
            for (const Particle& p : cells[getCellIndex(x, 1)]) {
                std::array<double,3> x_pos = p.getX();
                x_pos[1] = -x_pos[1]; // Mirroring on the bottom edge
                cells[getCellIndex(x, 0)].emplace_back(x_pos, p.getV(), p.getM(), p.getSigma(), p.getEpsilon(), p.getType(), 1);
            }
        }
        if (top_bc == BoundaryCondition::Reflecting)
        {
            for (const Particle& p : cells[getCellIndex(x, num_cells[1] - 2)]) {
                std::array<double,3> x_pos = p.getX();
                x_pos[1] = 2 * domain_size[1] - x_pos[1]; // Mirroring on the top edge
                cells[getCellIndex(x, num_cells[1] - 1)].emplace_back(x_pos, p.getV(), p.getM(), p.getSigma(), p.getEpsilon(), p.getType(), 1);
            }
        }
        // Periodic bottom -> top
        if (bottom_bc == BoundaryCondition::Periodic) {
            for (const Particle& p : cells[getCellIndex(x, 1)]) {
                auto x_pos = p.getX();
                x_pos[1] += domain_size[1];
                cells[getCellIndex(x, num_cells[1] - 1)].emplace_back(x_pos, p.getV(), p.getM(), 0, 2);
            }
        }
        // Periodic top -> bottom
        if (top_bc == BoundaryCondition::Periodic) {
            for (const Particle& p : cells[getCellIndex(x, num_cells[1] - 2)]) {
                auto x_pos = p.getX();
                x_pos[1] -= domain_size[1];
                cells[getCellIndex(x, 0)].emplace_back(x_pos, p.getV(), p.getM(), 0, 2);
            }
        }
    }
    // diagonal periodic ghost particles (Corners)
    const size_t max_x = num_cells[0] - 2;
    const size_t max_y = num_cells[1] - 2;

    // bottom left → top right
    if (left_bc == BoundaryCondition::Periodic && bottom_bc == BoundaryCondition::Periodic) {
        for (const Particle& p : cells[getCellIndex(1, 1)]) {
            auto x_pos = p.getX();
            x_pos[0] += domain_size[0];
            x_pos[1] += domain_size[1];
            cells[getCellIndex(max_x + 1, max_y + 1)].emplace_back(x_pos, p.getV(), p.getM(), 0, 2);
        }
    }

    // bottom right -> top left
    if (right_bc == BoundaryCondition::Periodic && bottom_bc == BoundaryCondition::Periodic) {
        for (const Particle& p : cells[getCellIndex(max_x, 1)]) {
            auto x_pos = p.getX();
            x_pos[0] -= domain_size[0];
            x_pos[1] += domain_size[1];
            cells[getCellIndex(0, max_y + 1)].emplace_back(x_pos, p.getV(), p.getM(), 0, 2);
        }
    }

    // top left -> bottom right
    if (left_bc == BoundaryCondition::Periodic && top_bc == BoundaryCondition::Periodic) {
        for (const Particle& p : cells[getCellIndex(1, max_y)]) {
            auto x_pos = p.getX();
            x_pos[0] += domain_size[0];
            x_pos[1] -= domain_size[1];
            cells[getCellIndex(max_x + 1, 0)].emplace_back(x_pos, p.getV(), p.getM(), 0, 2);
        }
    }

    // top right -> bottom left
    if (right_bc == BoundaryCondition::Periodic && top_bc == BoundaryCondition::Periodic) {
        for (const Particle& p : cells[getCellIndex(max_x, max_y)]) {
            auto x_pos = p.getX();
            x_pos[0] -= domain_size[0];
            x_pos[1] -= domain_size[1];
            cells[getCellIndex(0, 0)].emplace_back(x_pos, p.getV(), p.getM(), 0, 2);
        }
    }
}
/**
 * @brief delete particles in Halo (ghost particles, or particles that flew out)
 */
void LinkedCellContainer::deleteHaloParticles()
{
    // delete on the halo sides
    for (size_t y = 0; y < num_cells[1]; ++y) {
        cells[getCellIndex(0, y)].clear();
        cells[getCellIndex(num_cells[0] - 1, y)].clear();
    }
    // delete in upper and lower halo edge
    for (size_t x = 1; x < num_cells[0] - 1; ++x) {
        cells[getCellIndex(x, 0)].clear();
        cells[getCellIndex(x, num_cells[1] - 1)].clear();
    }
}
/**
 * @brief applies given function to all (normal) particles
 * @param  only_normal if only normal particles or also halo particles should be included (default false)
 */
void LinkedCellContainer::forEachParticle(const std::function<void(Particle&)>& f, bool only_normal)
{
    size_t y_start = 0; size_t x_start = 0; size_t x_end = num_cells[0]; size_t y_end = num_cells[1];
    if (only_normal) {y_start = 1; x_start = 1; x_end = num_cells[0] - 1; y_end = num_cells[1] - 1;}
    for (size_t y = y_start; y < y_end; y++)
    {
        for (size_t x = x_start; x < x_end; x++)
        {
            auto& currentCell = cells[getCellIndex(x, y)];
            for (auto& p : currentCell){
                f(p);
            }
        }
    }
}

/**
 * @brief applies given function to all particle pairs
 */
void LinkedCellContainer::forEachParticlePair(const std::function<void(Particle&, Particle&)>& f)
{
    /*
    Neighbors "forward" to avoid double computation:
    [N] [N] [N]
    [ ] [O] [N]
    [ ] [ ] [ ]
    */
    const std::vector<std::pair<int, int>> forward_neighbors = {
        {1, 0},{1, 1}, {0, 1}, {-1, 1}
    };
    for (size_t y = 0; y < num_cells[1]; y++) {
        for (size_t x = 0; x < num_cells[0]; x++) {
            auto& currentCell = cells[getCellIndex(x, y)];

            // 1. Pairs in the same cell
            for (size_t i = 0; i < currentCell.size(); ++i) {
                for (size_t j = i + 1; j < currentCell.size(); ++j) {
                    //std::cout << i << " " << j << std::endl;
                    if ( i == 23 && j == 24)
                    {
                     //   std::cout << "Here is error" << std::endl;
                    };
                    f(currentCell[i], currentCell[j]);
                }
            }

            //2. Pairs with neighbor cells (only "forward")
            for (const auto& [dx, dy] : forward_neighbors) {
                const size_t nx = x + dx;
                const size_t ny = y + dy;

                // skip if out of bounds
                if (nx >= num_cells[0] || ny >= num_cells[1] || x + dx < 0 || y + dy < 0)
                    continue;

                auto& neighborCell = cells[getCellIndex(nx, ny)];

                // pairs between currentCell and neighbor Cells
                for (auto& p1 : currentCell) {
                    for (auto& p2 : neighborCell) {
                        f(p1, p2);
                    }
                }
            }
        }
    }
}
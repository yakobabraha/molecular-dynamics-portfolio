//
// Created by yakob on 04.06.2025.
//
#include "LinkedCellContainer.h"
#include <cmath>
#include <iostream>
#include <stdexcept>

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
        std::cerr << "Particle out of bounds at position: ("
                  << pos[0] << ", " << pos[1] << ", " << pos[2]
                      << ") and cellIndex: (" << cell_x << ", " << cell_y << ")\n";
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
    num_particles++;
}
/**
 * @brief emplace a particle in container
 * @return void
 */
void LinkedCellContainer::emplaceParticle(std::array<double,3> x, std::array<double,3> v, double m, int type, double sigma, double epsilon, int state) {
    const size_t index = getCellIndexForPosition(x);
    cells[index].emplace_back(x, v, m, sigma, epsilon, type, state);
    num_particles++;
}
/**
 * @return Number of Normal Particles
 */
size_t LinkedCellContainer::getParticleNum() const
{
    return num_particles;
}

/**
 * @brief move Particles to their right cell & delete outflow cells or update ghost cells
 */
void LinkedCellContainer::updateContainer(bool is_left_reflective, bool is_right_reflective,
    bool is_bottom_reflective, bool is_top_reflective)
{
    updateCells();
    deleteHaloParticles();
    createGhostParticles(is_left_reflective, is_right_reflective, is_bottom_reflective, is_top_reflective);
}

/**
 * @brief Move particles into right Cells
 */
void LinkedCellContainer::updateCells() {
    // 1. collect all particles
    std::vector<Particle> allParticles;
    for (auto& cell : cells) {
        for (auto& p : cell) {
            allParticles.push_back(std::move(p));
        }
        cell.clear();
    }

    // 2. put particles into right cells
    for (auto& p : allParticles) {
        size_t index = getCellIndexForPosition(p.getX());
        cells[index].push_back(std::move(p));
    }
}
/**
 * @brief creates new ghost particles with type 1 (for reflection)
 */
void LinkedCellContainer::createGhostParticles(bool is_left_reflective, bool is_right_reflective,
    bool is_bottom_reflective, bool is_top_reflective) {
    // old ghost particles already removed in deleteHaloParticles()

    // ghost particles on the left and on the right
    for (size_t y = 1; y < num_cells[1] - 1; ++y) {
        if (is_left_reflective)
        {
            for (const Particle& p : cells[getCellIndex(1, y)]) {
                std::array<double,3> x = p.getX();
                x[0] = -x[0];  // Mirroring on the left wall
                cells[getCellIndex(0, y)].emplace_back(x, p.getV(), p.getM(), p.getSigma(), p.getEpsilon(), p.getType(),1);
                num_particles++;
            }
        }
        if (is_right_reflective)
        {
            for (const Particle& p : cells[getCellIndex(num_cells[0] - 2, y)]) {
                std::array<double,3> x = p.getX();
                x[0] = 2 * domain_size[0] - x[0]; // Mirroring on the right Wall
                cells[getCellIndex(num_cells[0] - 1, y)].emplace_back(x, p.getV(), p.getM(), p.getSigma(), p.getEpsilon(), p.getType(), 1);
                num_particles++;
            }
        }
    }

    // ghost particles for top and bottom edge
    for (size_t x = 1; x < num_cells[0] - 1; ++x) {
        if (is_bottom_reflective)
        {
            for (const Particle& p : cells[getCellIndex(x, 1)]) {
                std::array<double,3> x_pos = p.getX();
                x_pos[1] = -x_pos[1]; // Mirroring on the bottom edge
                cells[getCellIndex(x, 0)].emplace_back(x_pos, p.getV(), p.getM(), p.getSigma(), p.getEpsilon(), p.getType(), 1);
                num_particles++;
            }
        }
        if (is_top_reflective)
        {
            for (const Particle& p : cells[getCellIndex(x, num_cells[1] - 2)]) {
                std::array<double,3> x_pos = p.getX();
                x_pos[1] = 2 * domain_size[1] - x_pos[1]; // Mirroring on the top edge
                cells[getCellIndex(x, num_cells[1] - 1)].emplace_back(x_pos, p.getV(), p.getM(), p.getSigma(), p.getEpsilon(), p.getType(), 1);
                num_particles++;
            }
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
        num_particles -= cells[getCellIndex(0, y)].size();
        cells[getCellIndex(0, y)].clear();
        num_particles -= cells[getCellIndex(num_cells[0] - 1, y)].size();
        cells[getCellIndex(num_cells[0] - 1, y)].clear();
    }
    // delete in upper and lower halo edge
    for (size_t x = 1; x < num_cells[0] - 1; ++x) {
        num_particles -= cells[getCellIndex(x, 0)].size();
        cells[getCellIndex(x, 0)].clear();
        num_particles -= cells[getCellIndex(x, num_cells[1] - 1)].size();
        cells[getCellIndex(x, num_cells[1] - 1)].clear();
    }
}
/**
 * @brief applies given function to all normal particles
 */
void LinkedCellContainer::forEachParticle(const std::function<void(Particle&)>& f)
{
    for (size_t y = 0; y < num_cells[1]; y++)
    {
        for (size_t x = 0; x < num_cells[0]; x++)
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
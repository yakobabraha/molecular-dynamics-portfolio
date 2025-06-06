//
// Created by niko on 22.05.2025.
//

#ifndef MOLECULAR_DYNAMICS_SIMULATION4_CUBOIDFILEREADER_H
#define MOLECULAR_DYNAMICS_SIMULATION4_CUBOIDFILEREADER_H
#pragma once

#include "ParticleContainer.h"
#include <string>

/**
 * @brief Utility class to read multiple cuboid definitions from a file and generate particles accordingly.
 *
 * Each line in the file (except comments starting with '#') must contain the following values:
 *
 * x y z  N1 N2 N3  h  m  vx vy vz  thermalVel
 *
 * Where:
 * - (x, y, z): origin of the cuboid (lower-left-front corner)
 * - N1, N2, N3: number of particles per dimension
 * - h: spacing between particles
 * - m: mass of each particle
 * - (vx, vy, vz): initial velocity
 * - thermalVel: standard deviation for Brownian motion velocity
 */

class CuboidFileReader {
public:
    /**
     * @brief Reads a file and generates one or more cuboids into the provided container.
     *
     * @param container Reference to the particle container to fill
     * @param filename Path to the input file
     *
     * @throws std::runtime_error if the file cannot be read or contains invalid input
     */
    static void readCuboidsFromFile(ParticleContainer& container, const std::string& filename);
};

#endif //MOLECULAR_DYNAMICS_SIMULATION4_CUBOIDFILEREADER_H

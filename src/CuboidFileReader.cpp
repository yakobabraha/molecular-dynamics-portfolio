//
// Created by niko on 22.05.2025.

#include "CuboidFileReader.h"
#include "CuboidGenerator.h"
#include <fstream>
#include <sstream>
#include <stdexcept>


void CuboidFileReader::readCuboidsFromFile(ParticleContainer& container, const std::string& filename) {
    std::ifstream file(filename);
    if (!file.is_open()) {
        throw std::runtime_error("Could not open file: " + filename);
    }

    std::string line;
    int lineNumber = 0;
    while (getline(file, line)) {
        lineNumber++;
        if (line.empty() || line[0] == '#') continue;

        std::istringstream iss(line);
        std::array<double, 3> origin{};
        std::array<double, 3> velocity{};
        std::array<int, 3> dimensions{};
        double h, m, thermalVel;

        if (!(iss >> origin[0] >> origin[1] >> origin[2]
                  >> dimensions[0] >> dimensions[1] >> dimensions[2]
                  >> h >> m
                  >> velocity[0] >> velocity[1] >> velocity[2]
                  >> thermalVel)) {
            throw std::runtime_error("Invalid format in line " + std::to_string(lineNumber) + ": " + line);
        }

        // Optional: validate physical realism
        if (dimensions[0] <= 0 || dimensions[1] <= 0 || dimensions[2] <= 0) {
            throw std::runtime_error("Invalid dimensions in line " + std::to_string(lineNumber));
        }
        if (h <= 0.0 || m <= 0.0 || thermalVel < 0.0) {
            throw std::runtime_error("Invalid physical values in line " + std::to_string(lineNumber));
        }

        std::array<double, 3> domainSize = {0.0, 0.0, 0.0};

        CuboidGenerator::generateCuboid(container, origin, dimensions, h, m, velocity, thermalVel, domainSize);
    }
}


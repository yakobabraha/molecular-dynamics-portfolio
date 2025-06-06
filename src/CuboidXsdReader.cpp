// CuboidXsdReader.cpp
#include "CuboidXsdReader.hpp"
#include "SimulationConfigReader.hpp"
#include "CuboidGenerator.h"
#include "DiscGenerator.hpp"

#include <fstream>
#include <stdexcept>

void CuboidXsdReader::readCuboidsFromXml(ParticleContainer& container,
                                         const std::string& filename,
                                         double& outEndTime,
                                         double& outDeltaT,
                                         std::array<double, 3>& outDomainSize,
                                         double& outCutoffRadius,
                                         std::map<std::string, std::string>& outBoundaryConditions)
{
    // 1) Open the XML file
    std::ifstream ifs(filename);
    if (!ifs.is_open()) {
        throw std::runtime_error("Could not open XML file: " + filename);
    }

    // 2) Parse with XSD
    SimulationConfigReader reader(ifs, /*validate=*/true);

    // 2a) Extract simulation parameters:
    outEndTime = reader.getEndTime();
    outDeltaT  = reader.getDeltaT();
    outDomainSize = reader.getDomainSize();
    outCutoffRadius = reader.getCutoffRadius();
    outBoundaryConditions = reader.getBoundaryConditions();

    // 3) Extract all Cuboid structs
    std::vector<Cuboid> cuboids = reader.getCuboids();

    // 4) For each Cuboid, call your CuboidGenerator
    for (const auto& c : cuboids) {
        std::array<double, 3> origin     = { c.originX, c.originY, c.originZ };
        std::array<int, 3>    dimensions = { c.N1, c.N2, c.N3 };
        std::array<double, 3> baseV      = { c.vx, c.vy, c.vz };

        CuboidGenerator::generateCuboid(container,
                                        origin,
                                        dimensions,
                                        c.h,
                                        c.m,
                                        baseV,
                                        c.thermalVel);
    }
    // 5) Extract and generate Discs
    std::vector<Disc> discs = reader.getDiscs();
    for (const auto& d : discs) {
        std::array<double, 2> center = { d.centerX, d.centerY };
        std::array<double, 2> baseV = { d.vx, d.vy };

        DiscGenerator::generateDisc(container,
                                    center,
                                    d.radius,
                                    d.h,
                                    d.m,
                                    baseV,
                                    d.thermalVel);
    }
}

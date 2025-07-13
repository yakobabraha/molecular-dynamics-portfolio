// CuboidXsdReader.cpp
#include "CuboidXsdReader.hpp"
#include "SimulationConfigReader.hpp"
#include "CuboidGenerator.h"
#include "DiscGenerator.hpp"
#include "Thermostat.h"
#include "LinkedCellContainer.h"

#include <fstream>
#include <stdexcept>

void CuboidXsdReader::readSimulationParametersFromXml(
    const std::string& filename,
    double& outEndTime,
    double& outDeltaT,
    std::array<double, 3>& outDomainSize,
    double& outCutoffRadius,
    std::map<std::string, std::string>& outBoundaryConditions,
    ThermostatConfig& outThermostat,
    double& out_gravitational_constant,
    double out_start_time,
    bool no_output
) {
    std::ifstream ifs(filename);
    if (!ifs.is_open()) {
        throw std::runtime_error("Could not open XML file: " + filename);
    }

    SimulationConfigReader reader(ifs, /*validate=*/true);

    outEndTime = reader.getEndTime();
    outDeltaT = reader.getDeltaT();
    outDomainSize = reader.getDomainSize();
    outCutoffRadius = reader.getCutoffRadius();
    outBoundaryConditions = reader.getBoundaryConditions();
    outThermostat        = reader.getThermostatConfig();
    out_gravitational_constant = reader.getGravitationalConstant();
    out_start_time = reader.getStartTime();
    no_output = reader.getNoOutput();

}

void CuboidXsdReader::readParticlesFromXml(
    ParticleContainer& container,
    const std::string& filename,
    const std::array<double, 3>& domainSize
) {
    std::ifstream ifs(filename);
    if (!ifs.is_open()) {
        throw std::runtime_error("Could not open XML file: " + filename);
    }

    SimulationConfigReader reader(ifs, /*validate=*/true);

    std::vector<Cuboid> cuboids = reader.getCuboids();
    for (const auto& c : cuboids) {
        std::array<double, 3> origin = {c.originX, c.originY, c.originZ};
        std::array<int, 3> dimensions = {c.N1, c.N2, c.N3};
        std::array<double, 3> baseV = {c.vx, c.vy, c.vz};

        CuboidGenerator::generateCuboid(container, origin, dimensions,
                                        c.h, c.m, baseV, c.thermalVel, c.sigma, c.epsilon, c.type);
    }

    std::vector<Disc> discs = reader.getDiscs();
    for (const auto& d : discs) {
        std::array<double, 2> center = {d.centerX, d.centerY};
        std::array<double, 2> baseV = {d.vx, d.vy};

        DiscGenerator::generateDisc(container, center, d.radius,
                                    d.h, d.m, baseV, d.thermalVel, d.sigma, d.epsilon, d.type);
    }

    std::vector<Particle> particles = reader.getParticles();
    for (const auto& p : particles) {
        container.addParticle(p);
    }
}

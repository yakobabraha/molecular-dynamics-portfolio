// CuboidXsdReader.cpp
#include "CuboidXsdReader.hpp"
#include "CuboidGenerator.h"
#include "DiscGenerator.hpp"
#include "SimulationConfigReader.hpp"
#include "MembraneGenerator.h"

#include <fstream>
#include <stdexcept>
#include <spdlog/spdlog.h>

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
        bool& no_output,
        bool& apply_membrane_forces,
        int& k,
        double& r0,
        PullConfig& out_pull_config,
        bool& apply_smoothed_lj,
        double& rl,
        double& rc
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
    apply_membrane_forces = reader.getApplyMembraneForces();
    k = reader.getk();
    r0 = reader.getr0();
    out_pull_config = reader.getPullConfig();
    apply_smoothed_lj = reader.getApplySmoothedLJ();
    rl = reader.getrl();
    rc = reader.getrc();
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

    // 1) Handle cuboids and membranes
    std::vector<Cuboid> cuboids = reader.getCuboids();
    for (const auto& c : cuboids) {
        std::array<double, 3> origin = {c.originX, c.originY, c.originZ};

        if (c.isMembrane) {
            //sanity check
            if (c.N1 <= 0 || c.N2 <= 0 || c.N1*c.N2 > 10000) {
                SPDLOG_ERROR("Refusing to build a {}×{} membrane (too large!)", c.N1, c.N2);
                throw std::runtime_error("Membrane size out of bounds");
            }
            // generate a 2D membrane (ignore N3)
            MembraneGenerator::generateMembrane(
                    container,
                    origin,
                    c.N1,          // width
                    c.N2,          // height
                    c.h,           // spacing
                    c.m,           // mass
                    c.sigma,
                    c.epsilon,
                    c.type
            );
        }
        else {
            // regular cuboid
            std::array<int, 3> dimensions = {c.N1, c.N2, c.N3};
            std::array<double, 3> baseV = {c.vx, c.vy, c.vz};

            CuboidGenerator::generateCuboid(
                    container,
                    origin,
                    dimensions,
                    c.h, c.m,
                    baseV,
                    c.thermalVel,
                    c.sigma, c.epsilon,
                    c.type
            );
        }
    }

    // 2) Discs (unchanged)
    std::vector<Disc> discs = reader.getDiscs();
    for (const auto& d : discs) {
        std::array<double, 2> center = {d.centerX, d.centerY};
        std::array<double, 2> baseV  = {d.vx, d.vy};

        DiscGenerator::generateDisc(
                container, center, d.radius,
                d.h, d.m, baseV,
                d.thermalVel, d.sigma, d.epsilon, d.type
        );
    }

    // 3) Individual particles (unchanged)
    std::vector<Particle> particles = reader.getParticles();
    for (const auto& p : particles) {
        container.addParticle(p);
    }
}

std::vector<Particle*> CuboidXsdReader::selectPullTargets(
        ParticleContainer& container,
        const PullConfig& pullCfg
) {
    std::vector<Particle*> out;
    if (!pullCfg.present) return out;

    container.forEachParticle([&](Particle& p){
        auto [i,j] = p.getMembraneGridPosition();
        for (auto& node : pullCfg.nodes) {
            if (i == node.first && j == node.second) {
                out.push_back(&p);
                break;
            }
        }
    });
    return out;
}

void CuboidXsdReader::applyPullForces(
        const std::vector<Particle*>& targets,
        const PullConfig& pullCfg,
        double current_time
) {
    if (!pullCfg.present) return;
    if (current_time < pullCfg.startStep || current_time >= pullCfg.endStep) return;

    for (auto* p : targets) {
        p->getF()[2] += pullCfg.forceZ;
    }
}





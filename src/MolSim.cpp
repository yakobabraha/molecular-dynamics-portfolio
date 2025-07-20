#include "ParticleContainer.h"
#include "VTKOutputWriter.h"
#include "LennardJonesForceCalculator.h"
#include "CuboidXsdReader.hpp"
#include "Thermostat.h"
#include "GravitationalForceCalculator.h"
#include <spdlog/spdlog.h>
#include <spdlog/sinks/stdout_color_sinks.h>

#include <iostream>
#include <chrono>

#include "LinkedCellContainer.h"
#include "BoundaryCondition.h"
#include "CheckpointWriter.h"
#include "HarmonicForceCalculator.h"

/**** forward declaration of the calculation functions ****/


/**
 * calculate the position for all particles
 */
void calculateX();

/**
 * calculate the position for all particles
 */
void calculateV();

/**
 * get log Level from CMake Macro (given by CMake argument)
 */
spdlog::level::level_enum getLogLevelFromMacro();

/**
 * setup the spdLogger
 */
void setupLogger();



double end_time;
double delta_t;

std::unique_ptr<ParticleContainer> container;

int main(int argc, char *argsv[]) {
    setupLogger();
    SPDLOG_INFO("Hello from MolSim for PSE!");

    if (argc != 2) {
        SPDLOG_ERROR("Invalid arguments.");
        SPDLOG_INFO("Usage: ./MolSim <config.xml>");
        return 1;
    }

    const std::string xmlFile = argsv[1];


    // Simulation parameters from XML
    int k;
    bool no_output, apply_membrane_forces, apply_smoothed_lj;
    std::array<double, 3> domain_size;
    double cutoff_radius, gravitational_constant, current_time, r0, rl, rc;
    std::map<std::string, std::string> boundary_conditions;
    PullConfig out_pull_config;
    std::vector<Particle*> pulledParticles;

    current_time = 0.0;
    delta_t = 0.0;
    ThermostatConfig thermostatConfig;
    VelocityScalingThermostat thermostat{thermostatConfig};

    try {
        // Create container first
        // We need to extract domain and cutoff first, so use a temporary dummy
        LinkedCellContainer dummy({1.0, 1.0, 1.0}, 1.0, 0);
        container = std::make_unique<LinkedCellContainer>(dummy);


        // reads only parameters
        CuboidXsdReader::readSimulationParametersFromXml(
            argsv[1],
            end_time, delta_t,
            domain_size, cutoff_radius,
            boundary_conditions,
            thermostatConfig,
            gravitational_constant,
            current_time,
            no_output,
            apply_membrane_forces,
            k,
            r0,
            out_pull_config,
            apply_smoothed_lj,
            rl,
            rc
        );


        int parallel_strategy = 2;

        // initialize container
        container = std::make_unique<LinkedCellContainer>(domain_size, cutoff_radius, parallel_strategy);

        // generate particles
        CuboidXsdReader::readParticlesFromXml(*container, argsv[1], domain_size);

        thermostat.brownianKick(*container);

        pulledParticles = CuboidXsdReader::selectPullTargets(*container, out_pull_config);

    } catch (const std::exception& e) {
        SPDLOG_ERROR("Error parsing XML: {}", e.what());
        return 1;
    }
    SPDLOG_INFO("Input parsed.");

    no_output = false;

    if (no_output) {
        SPDLOG_INFO("[Benchmark Mode] VTK output disabled.");
    }

    //Boundaries
    BoundaryCondition left_bc   = stringToBoundaryCondition(boundary_conditions["left"]);
    BoundaryCondition right_bc   = stringToBoundaryCondition(boundary_conditions["right"]);
    BoundaryCondition bottom_bc   = stringToBoundaryCondition(boundary_conditions["bottom"]);
    BoundaryCondition top_bc   = stringToBoundaryCondition(boundary_conditions["top"]);
	BoundaryCondition back_bc     = stringToBoundaryCondition(boundary_conditions["back"]);
	BoundaryCondition front_bc    = stringToBoundaryCondition(boundary_conditions["front"]);

    int iteration = 0;

    auto sim_start = std::chrono::high_resolution_clock::now();

    size_t total_particle_updates = 0;

    LennardJonesForceCalculator ljCalc;
    GravitationalForceCalculator gCalc;
    HarmonicForceCalculator hCalc(k, r0);

    while (current_time < end_time) {
        calculateX();
        container->updateContainer(left_bc, right_bc, bottom_bc, top_bc, front_bc, back_bc);


        if(apply_smoothed_lj) {
            ljCalc.computeSmoothedLJForces(*container, rl, rc);
        } else if(apply_membrane_forces) {
            gCalc.applyUniformGravity(*container, {0.0, 0.0, gravitational_constant});
            hCalc.computeForces(*container);
            ljCalc.computeRepulsiveForces(*container);
            if(out_pull_config.present) {
                CuboidXsdReader::applyPullForces(pulledParticles, out_pull_config, current_time);
            }
        } else {
            //normal simulation
            gCalc.applyUniformGravity(*container, {0.0, gravitational_constant, 0.0});
            ljCalc.computeForces(*container);
        }




        size_t updated_this_step = 0;
        container->forEachParticle([&](const Particle &p) {
            if (p.getState() == 0) {  // assuming 0 = real particle
                updated_this_step++;
            }
        });
        total_particle_updates += updated_this_step;


        //calculate and apply velocities
        calculateV();
        thermostat(*container, iteration);

        iteration++;
        if (!no_output && iteration % 30 == 0) {
            std::unique_ptr<OutputWriter> writer = std::make_unique<VTKOutputWriter>();
            writer->writeOutput(*container, iteration);
        }
        if (!no_output && iteration % 10000 == 0)
        {
            std::string filename = "Checkpoint_" + std::to_string(iteration) + ".xml";
            CheckpointWriter::writeCheckpointXML(
                    *container,
                    current_time,
                    end_time,
                    delta_t,
                    gravitational_constant,
                    thermostatConfig,
                    domain_size,
                    cutoff_radius,
                    boundary_conditions,
                    filename
            );

        }

        SPDLOG_TRACE("Iteration {} finished.", iteration);
        current_time += delta_t;
    }

    auto sim_end = std::chrono::high_resolution_clock::now();
    std::chrono::duration<double> elapsed = sim_end - sim_start;

    std::cout << "Simulation runtime: " << elapsed.count() << "seconds" << std::endl;
    double updates_per_second = total_particle_updates / elapsed.count();
    SPDLOG_INFO("Total molecule updates: {}", total_particle_updates);
    SPDLOG_INFO("Molecule updates per second: {}", updates_per_second);
    SPDLOG_INFO("Output {}. Terminating...", (no_output ? "disabled" : "enabled"));
    return 0;
}

/**
 * @brief calculates the position of all particles
 * @return void
 */
void calculateX() {
  container->forEachParticle([](Particle &p)
  {
    if (p.getState() == 1) {
      return;
    }
    for (int i = 0; i < 3; i++) {
      p.getX()[i] += p.getV()[i] * delta_t +  delta_t * delta_t * 0.5 * p.getF()[i] / p.getM();
    }
    p.getOldF() = p.getF();
    p.getF().fill(0.0);
  });
}
/**
 * @brief calculates the velocity of all particles
 * @return void
 */
void calculateV() {
  container->forEachParticle([&](Particle &p)
  {
    for (int i = 0; i < 3; i++) {
      p.getV()[i] += 0.5 * (p.getF()[i] + p.getOldF()[i]) / p.getM() * delta_t;
    }
  });
}


/**
 * @brief setup the spd Logger
 */
void setupLogger()
{
    auto console_sink = std::make_shared<spdlog::sinks::stdout_color_sink_mt>();

    auto logger = std::make_shared<spdlog::logger>("MolSim", console_sink);

    spdlog::set_default_logger(logger);

    spdlog::set_level(static_cast<spdlog::level::level_enum>(SPDLOG_ACTIVE_LEVEL));
}

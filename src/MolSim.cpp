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



constexpr double start_time = 0;
double end_time;
double delta_t;

std::unique_ptr<ParticleContainer> container;

int main(int argc, char *argsv[]) {
    setupLogger();
    SPDLOG_INFO("Hello from MolSim for PSE!");

    if (argc < 2 || argc > 3) {
        SPDLOG_ERROR("Invalid arguments.");
        SPDLOG_INFO("Usage: ./MolSim <config.xml> [--no-output]");
        return 1;
    }

    const std::string xmlFile = argsv[1];
    bool output_enabled = true;
    if (argc == 3 && std::string(argsv[2]) == "--no-output") {
        output_enabled = false;
        SPDLOG_INFO("[Benchmark Mode] VTK output disabled.");
    }

    // Simulation parameters from XML
    std::array<double, 3> domain_size;
    double cutoff_radius, gravitational_constant;
    std::map<std::string, std::string> boundary_conditions;

    ThermostatConfig thermostatConfig;                       // bleibt gültig
    VelocityScalingThermostat thermostat{thermostatConfig};

    try {
        // Create container first
        // We need to extract domain and cutoff first, so use a temporary dummy
        LinkedCellContainer dummy({1.0, 1.0, 1.0}, 1.0);
        container = std::make_unique<LinkedCellContainer>(dummy);


        // reads only parameters
        CuboidXsdReader::readSimulationParametersFromXml(
            argsv[1],
            end_time, delta_t,
            domain_size, cutoff_radius,
            boundary_conditions,
            thermostatConfig,
            gravitational_constant
        );


        thermostat.brownianKick(*container);

        // initialize container
        container = std::make_unique<LinkedCellContainer>(domain_size, cutoff_radius);

        // generate particles
        CuboidXsdReader::readParticlesFromXml(*container, argsv[1], domain_size);

    } catch (const std::exception& e) {
        SPDLOG_ERROR("Error parsing XML: {}", e.what());
        return 1;
    }

    // Reflective boundaries
    bool is_left_reflective   = (boundary_conditions["left"]   == "reflecting");
    bool is_right_reflective  = (boundary_conditions["right"]  == "reflecting");
    bool is_bottom_reflective = (boundary_conditions["bottom"] == "reflecting");
    bool is_top_reflective    = (boundary_conditions["top"]    == "reflecting");

    double current_time = 0.0;
    int iteration = 0;

    auto sim_start = std::chrono::high_resolution_clock::now();

    while (current_time < end_time) {
        calculateX();

        container->updateContainer(is_left_reflective, is_right_reflective,
                                   is_bottom_reflective, is_top_reflective);

        //calculate and apply forces
        GravitationalForceCalculator::applyUniformGravity(*container, {0.0, gravitational_constant, 0.0});
        std::unique_ptr<ForceCalculator> force = std::make_unique<LennardJonesForceCalculator>();
        force->computeForces(*container);

        container->deleteHaloParticles();

        //calculate and apply velocities
        calculateV();
        thermostat(*container, iteration);

        iteration++;
        if (output_enabled && (iteration % 40 == 0 || iteration == 1)) {
            std::unique_ptr<OutputWriter> writer = std::make_unique<VTKOutputWriter>();
            writer->writeOutput(*container, iteration);
        }

        SPDLOG_TRACE("Iteration {} finished.", iteration);
        current_time += delta_t;
    }

    auto sim_end = std::chrono::high_resolution_clock::now();
    std::chrono::duration<double> elapsed = sim_end - sim_start;

    SPDLOG_INFO("Simulation runtime: {} seconds", elapsed.count());
    SPDLOG_INFO("Output {}. Terminating...", (output_enabled ? "enabled" : "disabled"));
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
      return; //dont bother with ghost particles
    }
    for (int i = 0; i < 3; i++) {
      p.getX()[i] += p.getV()[i] * delta_t +  delta_t * delta_t * 0.5 * p.getF()[i] / p.getM();
    }
    p.getOldF() = p.getF()  ;
    p.getF() = {0};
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
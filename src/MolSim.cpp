#include "CuboidFileReader.h"
#include "ParticleContainer.h"
#include "VTKOutputWriter.h"
#include "LennardJonesForceCalculator.h"
#include <spdlog/spdlog.h>
#include <spdlog/sinks/stdout_color_sinks.h>

#include <iostream>
#include <chrono>

#include "DirectSumContainer.h"
#include "LinkedCellContainer.h"
#include "ParticleGenerator.h"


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

  if (argc < 4 || argc > 5) {
    SPDLOG_ERROR("Erroneous programme call!");
    SPDLOG_INFO("./MolSim filename end_time delta_t");
    return 1;
  }

  bool output_enabled = true;
  if(argc == 5 && std::string(argsv[4]) == "--no-output") {
      output_enabled = false;
      SPDLOG_INFO("[Benchmark Mode] VTK output disabled.");
  }

  try {
    end_time = std::stod(argsv[2]);
    delta_t = std::stod(argsv[3]);
  } catch (const std::invalid_argument& e) {
      SPDLOG_ERROR("One of the numeric arguments is not a valid number.");
      SPDLOG_INFO("./MolSim filename end_time delta_t");
      return 1;
  } catch (const std::out_of_range& e) {
      SPDLOG_ERROR("One of the numeric arguments is out of range.");
      SPDLOG_INFO("./MolSim filename end_time delta_t");
      return 1;
  }
  // HARDCODED FOR NOW
  //container = std::make_unique<DirectSumContainer>();
  bool is_left_reflective = true, is_right_reflective = true;
  bool is_bottom_reflective = true, is_top_reflective = true;
  std::array<double, 3> domain_size = {120., 50., 1.};
  double cutoff = 3.;
  container = std::make_unique<LinkedCellContainer>(domain_size, cutoff);
  //CuboidFileReader::readCuboidsFromFile(*container, argsv[1]);
  const std::array<double, 3>& center = {60, 25, 0};
  double h = 1.1225;
  int radiusInParticles = 15;
  double m = 1.0;
  const std::array<double, 3>& baseVelocity = {0.0, -10.0, 0.0};
  double thermalVel = 0.1;
  double epsilon = 5.0, sigma = 1.0;
  ParticleGenerator::generateDisc(*container, center, h, radiusInParticles, m, baseVelocity, thermalVel);

  double current_time = start_time;
  int iteration = 0;

  // start benchmark timer
  auto sim_start = std::chrono::high_resolution_clock::now();

  // for this loop, we assume: current x, current f and current v are known
  while (current_time < end_time) {
    // calculate new x
    calculateX();
    // update Container (important for linkedCellContainer: updateCells, removeOutflowParticles/updateGhostParticles
    container->updateContainer(is_left_reflective, is_right_reflective, is_bottom_reflective,is_top_reflective);
    // calculate new f
    std::unique_ptr<ForceCalculator> force = std::make_unique<LennardJonesForceCalculator>(epsilon, sigma);
    force->computeForces(*container);
    // calculate new v
    calculateV();

    iteration++;
    if (output_enabled && iteration % 10 == 0) {
        std::unique_ptr<OutputWriter> writer = std::make_unique<VTKOutputWriter>();
        writer->writeOutput(*container, iteration);
    }
    SPDLOG_TRACE("Iteration {} finished.", iteration);

    current_time += delta_t;
  }
  // End benchmark timer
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
    if (p.getType() == 1) {
      return; //dont bother with ghost particles
    }
    for (int i = 0; i < 3; i++) {
      p.getX()[i] += p.getV()[i] * delta_t +  delta_t * delta_t * 0.5 * p.getF()[i] / p.getM();
    }
    p.getOldF() = p.getF()  ;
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
 * @brief get log Level from CMake Macro (given by CMake argument)
 * @return log Level (trace, debug, info, warn, error, critical)
 */
spdlog::level::level_enum getLogLevelFromMacro()
{
    std::string log_level = LOG_LEVEL;
    if (log_level == "trace") return spdlog::level::trace;
    if (log_level == "debug") return spdlog::level::debug;
    if (log_level == "info") return spdlog::level::info;
    if (log_level == "warn") return spdlog::level::warn;
    if (log_level == "error") return spdlog::level::err;
    if (log_level == "critical") return spdlog::level::critical;
    return spdlog::level::info; // default
}

/**
 * @brief setup the spd Logger
 */
void setupLogger()
{
    auto console_sink = std::make_shared<spdlog::sinks::stdout_color_sink_mt>();

    auto logger = std::make_shared<spdlog::logger>("MolSim", console_sink);

    spdlog::set_default_logger(logger);

    spdlog::set_level(getLogLevelFromMacro());
}
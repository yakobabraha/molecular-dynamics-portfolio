#include "CuboidFileReader.h"
#include "ParticleContainer.h"
#include "VTKOutputWriter.h"
#include "LennardJonesForceCalculator.h"


#include <iostream>
#include <chrono>


/**** forward declaration of the calculation functions ****/


/**
 * calculate the position for all particles
 */
void calculateX();

/**
 * calculate the position for all particles
 */
void calculateV();



constexpr double start_time = 0;
double end_time;
double delta_t;

ParticleContainer container;

int main(int argc, char *argsv[]) {

  std::cout << "Hello from MolSim for PSE!" << std::endl;

  if (argc < 4 || argc > 5) {
    std::cout << "Erroneous programme call! " << std::endl;
    std::cout << "./MolSim filename end_time delta_t" << std::endl;
    return 1;
  }

  bool output_enabled = true;
  if(argc == 5 && std::string(argsv[4]) == "--no-output") {
      output_enabled = false;
      std::cout << "[Benchmark Mode] VTK output disabled.\n";
  }

  try {
    end_time = std::stod(argsv[2]);
    delta_t = std::stod(argsv[3]);
  } catch (const std::invalid_argument& e) {
      std::cerr << "Error: One of the numeric arguments is not a valid number." << std::endl;
      std::cout << "./MolSim filename end_time delta_t" << std::endl;
      return 1;
  } catch (const std::out_of_range& e) {
      std::cerr << "Error: One of the numeric arguments is out of range." << std::endl;
      std::cout << "./MolSim filename end_time delta_t" << std::endl;
      return 1;
  }

  CuboidFileReader fileReader;
  fileReader.readCuboidsFromFile(container, argsv[1]);

  double current_time = start_time;
  int iteration = 0;

  // start benchmark timer
  auto sim_start = std::chrono::high_resolution_clock::now();

  // for this loop, we assume: current x, current f and current v are known
  while (current_time < end_time) {
    // calculate new x
    calculateX();
    // calculate new f
    std::unique_ptr<ForceCalculator> force = std::make_unique<LennardJonesForceCalculator>();
    force->computeForces(container);
    // calculate new v
    calculateV();

    iteration++;
    if (output_enabled && iteration % 10 == 0) {
        std::unique_ptr<OutputWriter> writer = std::make_unique<VTKOutputWriter>();
        writer->writeOutput(container, iteration);
    }
    std::cout << "Iteration " << iteration << " finished." << std::endl;

    current_time += delta_t;
  }
  // End benchmark timer
  auto sim_end = std::chrono::high_resolution_clock::now();
  std::chrono::duration<double> elapsed = sim_end - sim_start;

  std::cout << "Simulation runtime: " << elapsed.count() << " seconds" << std::endl;
  std::cout << "Output " << (output_enabled ? "enabled" : "disabled") << ". Terminating..." << std::endl;
  return 0;
}

/**
 * @brief calculates the position of all particles
 * @return void
 */
void calculateX() {
  for (auto &p : container.getParticles()) {
      for (int i = 0; i < 3; i++) {
          p.getX()[i] += p.getV()[i] * delta_t +  delta_t * delta_t * 0.5 * p.getF()[i] / p.getM();
      }
      p.getOldF() = p.getF();

  }
}
/**
 * @brief calculates the velocity of all particles
 * @return void
 */
void calculateV() {
  for (auto &p : container.getParticles()) {
      for (int i = 0; i < 3; i++) {
          p.getV()[i] += 0.5 * (p.getF()[i] + p.getOldF()[i]) / p.getM() * delta_t;
      }
  }
}


#include "FileReader.h"
#include "ParticleContainer.h"
#include "outputWriter/XYZWriter.h"
#include "outputWriter/VTKWriter.h"
#include "NewtonForceCalculator.h"
#include "VTKOutputWriter.h"


#include <iostream>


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
 * plot the particles to a xyz-file
 */
void plotParticles(int iteration);

constexpr double start_time = 0;
double end_time;
double delta_t;

ParticleContainer container;

int main(int argc, char *argsv[]) {

  std::cout << "Hello from MolSim for PSE!" << std::endl;
  if (argc != 4) {
    std::cout << "Erroneous programme call! " << std::endl;
    std::cout << "./MolSim filename end_time delta_t" << std::endl;
    return 1;
  }

  std::string filename = argsv[1];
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

  FileReader fileReader;
  fileReader.readFile(container, argsv[1]);

  double current_time = start_time;

  int iteration = 0;

  // for this loop, we assume: current x, current f and current v are known
  while (current_time < end_time) {
    // calculate new x
    calculateX();
    // calculate new f
    std::unique_ptr<ForceCalculator> force = std::make_unique<NewtonForceCalculator>();
    force->computeForces(container);
    // calculate new v
    calculateV();

    iteration++;
    if (iteration % 10 == 0) {
        std::unique_ptr<OutputWriter> writer = std::make_unique<VTKOutputWriter>();
        writer->writeOutput(container, iteration);
    }
    std::cout << "Iteration " << iteration << " finished." << std::endl;

    current_time += delta_t;
  }

  std::cout << "output written. Terminating..." << std::endl;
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


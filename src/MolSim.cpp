
#include "FileReader.h"
#include "ParticleContainer.h"
#include "outputWriter/XYZWriter.h"
#include "outputWriter/VTKWriter.h"
#include "utils/ArrayUtils.h"

#include <iostream>
#include <list>

/**** forward declaration of the calculation functions ****/

/**
 * calculate the force for all particles
 */
void calculateF();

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
    std::cout << "./molsym filename" << std::endl;
    return 1;
  }

  std::string filename = argsv[1];

  end_time = std::stod(argsv[2]);
  delta_t = std::stod(argsv[3]);

  FileReader fileReader;
  fileReader.readFile(container.getParticles(), argsv[1]);

  double current_time = start_time;

  int iteration = 0;

  // for this loop, we assume: current x, current f and current v are known
  while (current_time < end_time) {
    // calculate new x
    calculateX();
    // calculate new f
    calculateF();
    // calculate new v
    calculateV();

    iteration++;
    if (iteration % 10 == 0) {
      plotParticles(iteration);
    }
    std::cout << "Iteration " << iteration << " finished." << std::endl;

    current_time += delta_t;
  }

  std::cout << "output written. Terminating..." << std::endl;
  return 0;
}

void calculateF() {
    // First, reset all forces to zero
    for (auto& p : container.getParticles()) {
        p.getF() = {0.0, 0.0, 0.0};
    }

    // Compute pairwise forces
    for (auto it1 = container.begin(); it1 != container.end(); ++it1) {
        auto& p1 = *it1;
        auto it2 = it1;
        ++it2;  // Start from next particle to avoid double counting and self-interaction

        for (; it2 != container.end(); ++it2) {
            auto& p2 = *it2;

            std::array<double, 3> dx;
            double distSquared = 0.0;

            // Compute displacement and squared distance
            for (int i = 0; i < 3; ++i) {
                dx[i] = p2.getX()[i] - p1.getX()[i];
                distSquared += dx[i] * dx[i];
            }

            double dist = std::sqrt(distSquared);
            double distCubed = dist * dist * dist;

            // Avoid division by zero
            if (distCubed < 1e-12) continue;

            double factor = (p1.getM() * p2.getM()) / distCubed;

            std::array<double, 3> f_ij;
            for (int i = 0; i < 3; ++i) {
                f_ij[i] = factor * dx[i];
                p1.getF()[i] += f_ij[i];       // Apply force to particle 1
                p2.getF()[i] -= f_ij[i];       // Newton's 3rd law: equal and opposite to particle 2
            }
        }
    }
}

void calculateX() {
  for (auto &p : container.getParticles()) {
      for (int i = 0; i < 3; i++) {
          p.getX()[i] += p.getV()[i] * delta_t +  delta_t * delta_t * 0.5 * p.getF()[i] / p.getM();
      }
      p.getOldF() = p.getF();

  }
}

void calculateV() {
  for (auto &p : container.getParticles()) {
      for (int i = 0; i < 3; i++) {
          p.getV()[i] += 0.5 * (p.getF()[i] + p.getOldF()[i]) / p.getM() * delta_t;
      }
  }
}

void plotParticles(int iteration) {
  std::string out_name("MD_vtk");
  outputWriter::VTKWriter writer;
  writer.initializeOutput(container.getParticles().size());

  for (auto &p : container.getParticles()) {
      writer.plotParticle(p);
  }

  writer.writeFile(out_name, iteration);
}

//
// Created by yakob on 26.06.2025.
//

#ifndef CHECKPOINTWRITER_H
#define CHECKPOINTWRITER_H

#include <fstream>
#include <vector>
#include <string>
#include "Particle.h"


class CheckpointWriter {
public:
    /**
    * @brief writes checkpoint xml file
    *
    * @param container container of all particles
    * @param start_time start_time of checkpoint
    * @param end_time endtime of whole simulation
    * @param deltaT time steps of simulation
    * @param filename the name of checkpoint file
    * @return void
    */
    static void writeCheckpointXML(ParticleContainer& container, double start_time, double end_time, double deltaT, const std::string& filename)
    {
        std::ofstream file(filename);
        if (!file.is_open()) {
            std::cerr << "Error opening Checkpoint file: " << filename << std::endl;
            return;
        }

        file << "<?xml version=\"1.0\" encoding=\"UTF-8\"?>\n";
        file << "<MolSimConfig xmlns=\"http://tum.de/molsim\"\n";
        file << "              xmlns:xsi=\"http://www.w3.org/2001/XMLSchema-instance\"\n";
        file << "              xsi:schemaLocation=\"http://tum.de/molsim MolSimConfig.xsd\">\n";

        file << "  <SimulationParameters>\n";
        file << "    <StartTime>" << start_time << "</StartTime>\n";
        file << "    <EndTime>" << end_time << "</EndTime>\n";
        file << "    <DeltaT>" << deltaT << "</DeltaT>\n";
        file << "  </SimulationParameters>\n";

        file << "  <Particles>\n";
        container.forEachParticle([&file](Particle& p){
            file << "    <Particle>\n";
            file << "      <Type>" << p.getType() << "</Type>\n";
            file << "      <Mass>" << p.getM() << "</Mass>\n";

            file << "      <X>" << p.getX()[0] << "</X>\n";
            file << "      <Y>" << p.getX()[1] << "</Y>\n";
            file << "      <Z>" << p.getX()[2] << "</Z>\n";

            file << "      <Vx>" << p.getV()[0] << "</Vx>\n";
            file << "      <Vy>" << p.getV()[1] << "</Vy>\n";
            file << "      <Vz>" << p.getV()[2] << "</Vz>\n";

            file << "      <Fx>" << p.getF()[0] << "</Fx>\n";
            file << "      <Fy>" << p.getF()[1] << "</Fy>\n";
            file << "      <Fz>" << p.getF()[2] << "</Fz>\n";

            file << "      <OldFx>" << p.getOldF()[0] << "</OldFx>\n";
            file << "      <OldFy>" << p.getOldF()[1] << "</OldFy>\n";
            file << "      <OldFz>" << p.getOldF()[2] << "</OldFz>\n";

            file << "      <State>" << p.getState() << "</State>\n"; // for differenciating ghost and normal particles

            file << "    </Particle>\n";
        });
        file << "  </Particles>\n";
        file << "</MolSimConfig>\n";

        file.close();
    }
};



#endif //CHECKPOINTWRITER_H

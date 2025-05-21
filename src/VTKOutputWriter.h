#ifndef VTKOUTPUTWRITER_H
#define VTKOUTPUTWRITER_H

#include "OutputWriter.h"
#include "outputWriter/VTKWriter.h"
#include "ParticleContainer.h"

class VTKOutputWriter : public OutputWriter {
public:
    /**
     * @brief writes output for visualization toolkit
     *
     * @param container container of all particles
     * @param iteration current iteration of simulation
     * @return void
     */
    void writeOutput(const ParticleContainer& container, int iteration) override {
        std::string out_name("MD_vtk");
        outputWriter::VTKWriter writer;
        writer.initializeOutput(container.getParticles().size());

        for (const auto &p : container.getParticles()) {
            writer.plotParticle(p);
        }

        writer.writeFile(out_name, iteration);
    }
};

#endif //VTKOUTPUTWRITER_H

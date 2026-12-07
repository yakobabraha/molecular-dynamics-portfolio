#ifndef CHECKPOINTWRITER_H
#define CHECKPOINTWRITER_H

#include <cmath>
#include <fstream>
#include <iomanip>
#include <limits>
#include <map>
#include <array>
#include <string>
#include <spdlog/spdlog.h>
#include "ParticleContainer.h"
#include "Particle.h"
#include "Thermostat.h"

class CheckpointWriter {
public:
    /**
     * @brief Writes a checkpoint XML including simulation parameters, thermostat,
     *        domain size, cutoff radius, boundary conditions, and particles.
     *
     * @param container            Container holding all particles.
     * @param start_time           Simulation time at checkpoint.
     * @param end_time             Total simulation end time.
     * @param deltaT               Time step size.
     * @param gravity              Gravitational constant.
     * @param tcfg                 ThermostatConfig with T_init, n_step, etc.
     * @param smoothedLJ           Whether the Lennard-Jones force is smoothed.
     * @param smoothingStart       Distance where smoothing begins.
     * @param smoothingCutoff      Distance where the smoothed force reaches zero.
     * @param domainSize           Domain dimensions {X, Y, Z}.
     * @param cutoffRadius         Interaction cutoff radius.
     * @param boundaryConditions   Map<Direction,Type> for boundaries.
     * @param filename             Output XML filename.
     */
    static void writeCheckpointXML(
            ParticleContainer&                       container,
            double                                   start_time,
            double                                   end_time,
            double                                   deltaT,
            double                                   gravity,
            const ThermostatConfig&                  tcfg,
            bool                                     smoothedLJ,
            double                                   smoothingStart,
            double                                   smoothingCutoff,
            const std::array<double,3>&              domainSize,
            double                                   cutoffRadius,
            const std::map<std::string,std::string>& boundaryConditions,
            const std::string&                       filename
    ) {
        std::ofstream file{filename};
        if (!file.is_open()) {
            spdlog::error("Error opening checkpoint file: {}", filename);
            return;
        }

        file << std::setprecision(std::numeric_limits<double>::max_digits10);
        file << "<?xml version=\"1.0\" encoding=\"UTF-8\"?>\n"
             << "<MolSimConfig xmlns=\"http://tum.de/molsim\"\n"
             << "              xmlns:xsi=\"http://www.w3.org/2001/XMLSchema-instance\"\n"
             << "              xsi:schemaLocation=\"http://tum.de/molsim MolSimConfig.xsd\">\n\n";


        file << "  <SimulationParameters>\n"
             << "    <StartTime>" << start_time << "</StartTime>\n"
             << "    <EndTime>"   << end_time   << "</EndTime>\n"
             << "    <DeltaT>"    << deltaT     << "</DeltaT>\n"
             << "    <GravitationalConstant>" << gravity << "</GravitationalConstant>\n"
             << "    <NoOutput>false</NoOutput>\n";
        if (tcfg.n_step != 0) {
            file << "    <Thermostat>\n"
                 << "      <Tinit>" << tcfg.T_init << "</Tinit>\n"
                 << "      <BrownianInit>false</BrownianInit>\n"
                 << "      <Nthermostat>" << tcfg.n_step << "</Nthermostat>\n";
            if (!std::isnan(tcfg.T_target)) {
                file << "      <Target>" << tcfg.T_target << "</Target>\n";
            }
            if (std::isfinite(tcfg.dT_max)) {
                file << "      <DeltaT>" << tcfg.dT_max << "</DeltaT>\n";
            }
            file << "      <Gradual>" << (tcfg.gradual ? "true" : "false") << "</Gradual>\n"
                 << "    </Thermostat>\n";
        }
        if (smoothedLJ) {
            file << "    <ApplySmoothedLJ>true</ApplySmoothedLJ>\n"
                 << "    <rl>" << smoothingStart << "</rl>\n"
                 << "    <rc>" << smoothingCutoff << "</rc>\n";
        }
        file << "  </SimulationParameters>\n\n";


        if (container.getParticleNum() != 0) {
            file << "  <Particles>\n";
            container.forEachParticle([&file](const Particle& p) {
                file << "    <Particle>\n";
                file << "      <Type>"     << p.getType()    << "</Type>\n";
                file << "      <Mass>"     << p.getM()       << "</Mass>\n";
                file << "      <X>"        << p.getX()[0]    << "</X>\n";
                file << "      <Y>"        << p.getX()[1]    << "</Y>\n";
                file << "      <Z>"        << p.getX()[2]    << "</Z>\n";
                file << "      <Vx>"       << p.getV()[0]    << "</Vx>\n";
                file << "      <Vy>"       << p.getV()[1]    << "</Vy>\n";
                file << "      <Vz>"       << p.getV()[2]    << "</Vz>\n";
                file << "      <Fx>"       << p.getF()[0]    << "</Fx>\n";
                file << "      <Fy>"       << p.getF()[1]    << "</Fy>\n";
                file << "      <Fz>"       << p.getF()[2]    << "</Fz>\n";
                file << "      <OldFx>"    << p.getOldF()[0] << "</OldFx>\n";
                file << "      <OldFy>"    << p.getOldF()[1] << "</OldFy>\n";
                file << "      <OldFz>"    << p.getOldF()[2] << "</OldFz>\n";
                file << "      <State>"    << p.getState()   << "</State>\n";
                file << "      <Sigma>"    << p.getSigma()   << "</Sigma>\n";
                file << "      <Epsilon>"  << p.getEpsilon() << "</Epsilon>\n";
                file << "    </Particle>\n";
            }, true);
            file << "  </Particles>\n";
        }

        // DomainSize
        file << "  <DomainSize>\n"
             << "    <X>" << domainSize[0] << "</X>"
             << "<Y>" << domainSize[1] << "</Y>"
             << "<Z>" << domainSize[2] << "</Z>\n"
             << "  </DomainSize>\n\n";

        // CutoffRadius
        file << "  <CutoffRadius>" << cutoffRadius << "</CutoffRadius>\n\n";

        // BoundaryConditions
        file << "  <BoundaryConditions>\n";
        for (auto const& [dir, typ] : boundaryConditions) {
            file << "    <BoundaryCondition>"
                 << "<Direction>" << dir << "</Direction>"
                 << "<Type>"      << typ << "</Type>"
                 << "</BoundaryCondition>\n";
        }
        file << "  </BoundaryConditions>\n\n"
        << "</MolSimConfig>\n";

        file.close();
    }
};

#endif // CHECKPOINTWRITER_H

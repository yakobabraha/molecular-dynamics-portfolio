// CuboidXsdReader.hpp
#pragma once

#include "ParticleContainer.h"
#include "Thermostat.h"
#include <map>
#include <string>

class CuboidXsdReader {
public:
    /// Reads all <Cuboid>…</Cuboid> entries, generates particles, and
    /// also returns the end_time and delta_t from the XML.
    ///
    /// @param container   your ParticleContainer to fill
    /// @param filename    path to the .xml file
    /// @param outEndTime  will be set to the <EndTime> value
    /// @param outDeltaT   will be set to the <DeltaT> value
    static void readSimulationParametersFromXml(
            const std::string& filename,
            double& outEndTime, double& outDeltaT,
            std::array<double,3>& outDomainSize,
            double& outCutoffRadius,
            std::map<std::string,std::string>& outBoundaryConditions,
            ThermostatConfig& outThermostat,
            double& out_gravitational_constant,
            double start_time
    );

    static void readParticlesFromXml(
        ParticleContainer& container,
        const std::string& filename,
        const std::array<double, 3>& domainSize
    );

};

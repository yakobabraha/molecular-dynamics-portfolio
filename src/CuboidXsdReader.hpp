// CuboidXsdReader.hpp
#pragma once

#include "ParticleContainer.h"
#include "Thermostat.h"
#include <map>
#include <string>

#ifndef pullconfigfake
#define pullconfigfake
struct PullConfig {
    bool     present    = false;
    double   forceZ     = 0.0;
    long     startStep  = 0;
    long     endStep    = 15000;
    std::vector<std::pair<int,int>> nodes;  // (i,j) pairs
};
#endif


class CuboidXsdReader {
public:
    /// Reads all <Cuboid>…</Cuboid> entries, generates particles, and
    /// reads global simulation parameters from the XML configuration.
    ///
    /// @param filename                 Path to the .xml file.
    /// @param outEndTime               Will be set to the <EndTime> value.
    /// @param outDeltaT                Will be set to the <DeltaT> value.
    /// @param outDomainSize            Will be set to the <DomainSize> values (x, y, z).
    /// @param outCutoffRadius          Will be set to the <CutoffRadius> value.
    /// @param outBoundaryConditions    Will be filled with boundary condition settings (e.g., {"x": "periodic"}).
    /// @param outThermostat            Will be filled with optional thermostat settings if specified.
    /// @param out_gravitational_constant Will be set to the gravitational constant if specified (0.0 otherwise).
    /// @param start_time               Simulation start time (used as input to initialize the thermostat, if needed).
    /// @param no_output                Determines wether vtk output will be active during the simulation
    /// @param apply_membrane_forces    Determnies wether Harmonic Force Potential is applied
    /// @param k                        Harmonic Force Parameter
    /// @param r0                       Harmonic Force Parameter
    /// @param outPullConfig            allows us to have a constant force to act on specific particles
    static void readSimulationParametersFromXml(
            const std::string& filename,
            double& outEndTime, double& outDeltaT,
            std::array<double,3>& outDomainSize,
            double& outCutoffRadius,
            std::map<std::string,std::string>& outBoundaryConditions,
            ThermostatConfig& outThermostat,
            double& out_gravitational_constant,
            double start_time,
            bool& no_output,
            bool& apply_membrane_forces,
            int& k,
            double& r0,
            PullConfig& out_Pull_Config,
            bool& apply_smoothed_lj,
            double& rl,
            double& rc
    );

    static void readParticlesFromXml(
            ParticleContainer& container,
            const std::string& filename,
            const std::array<double, 3>& domainSize
    );

    static std::vector<Particle*> selectPullTargets(
            ParticleContainer& container,
            const PullConfig& pullCfg
    );

    static void applyPullForces(
            const std::vector<Particle*>& targets,
            const PullConfig& pullCfg,
            double current_time
    );


};
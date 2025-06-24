#pragma once
#include <string>
#include <vector>
#include <istream>
#include <memory>
#include <limits>
#include "MolSimConfig.hxx"

/// Plain data struct matching CuboidType in the XSD
struct Cuboid {
    double originX, originY, originZ;
    int    N1, N2, N3;
    double h, m;
    double vx, vy, vz;
    double thermalVel;
};

struct Disc {
    double centerX;
    double centerY;
    int radius;               // in number of particles (not units)
    double h;
    double m;
    double vx;
    double vy;
    double thermalVel;
};

struct ThermostatConfig {
    double T_init = 0.0;
    double T_target = std::numeric_limits<double>::quiet_NaN();  // optional
    int n_thermostat = 0;
    double delta_T = std::numeric_limits<double>::infinity();   // optional
    bool gradual = false;
    bool brownianInit = false;
};


/// Reads the MolSimConfig XML using XSD tree mapping.
/// Throws std::runtime_error on parse/validation errors.
class SimulationConfigReader {
public:
    /// Construct and parse from any std::istream (e.g. ifstream or stringstream).
    /// If validate==true, uses XSD validation; otherwise, disables validation.
    explicit SimulationConfigReader(std::istream& in, bool validate = true);

    /// Get global simulation parameters
    double             getEndTime()  const;  // <EndTime>
    double             getDeltaT()   const;  // <DeltaT>
    bool               getNoOutput() const;  // <NoOutput> or false if absent


    std::array<double, 3> getDomainSize() const;
    double getCutoffRadius() const;

    std::map<std::string, std::string> getBoundaryConditions() const;
    /// Get a vector of Cuboid structs—one per <Cuboid> element
    std::vector<Cuboid> getCuboids()  const;
    std::vector<Disc> getDiscs() const;

    ThermostatConfig getThermostatConfig() const;

private:
    // Underlying root pointer (auto_ptr or unique_ptr depending on XSD version)
    std::unique_ptr<molsim::MolSimConfigType> _root;
};

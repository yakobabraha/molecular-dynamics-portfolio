#pragma once
#include <string>
#include <vector>
#include <istream>
#include <memory>
#include <limits>
#include "MolSimConfig.hxx"
#include "Thermostat.h"

/// Plain data struct matching CuboidType in the XSD
struct Cuboid {
    double originX, originY, originZ;
    int    N1, N2, N3;
    double h, m;
    double vx, vy, vz;
    double thermalVel;
    double sigma;
    double epsilon;
    int type;
    bool isMembrane = false;
};

struct Disc {
    double centerX;
    double centerY;
    int radius;
    double h;
    double m;
    double vx;
    double vy;
    double thermalVel;
    double sigma;
    double epsilon;
    int type;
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
    bool               getApplyMembraneForces() const;


    std::array<double, 3> getDomainSize() const;
    double getCutoffRadius() const;

    std::map<std::string, std::string> getBoundaryConditions() const;
    /// Get a vector of Cuboid structs—one per <Cuboid> element
    std::vector<Cuboid> getCuboids()  const;
    std::vector<Disc> getDiscs() const;
    /// Returns the list of checkpoint‐particles as simulation‐ready Particle objects
    std::vector<Particle> getParticles() const;

    ThermostatConfig getThermostatConfig() const;

    /// Returns the gravitational constant G as read from the XML (0 if omitted)
    double getGravitationalConstant() const;

    /// Returns the optional simulation start time (0.0 if not present)
    double getStartTime() const;

    double getr0() const;

    int getk() const;

private:
    // Underlying root pointer (auto_ptr or unique_ptr depending on XSD version)
    std::unique_ptr<molsim::MolSimConfigType> _root;
};

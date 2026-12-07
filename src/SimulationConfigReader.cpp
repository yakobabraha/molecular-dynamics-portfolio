#include "SimulationConfigReader.hpp"
#include <iostream>
#include <xsd/cxx/tree/parsing.hxx> // XSD tree‐mapping parser
#include <xsd/cxx/tree/exceptions.hxx>
#include <stdexcept>
#include <array>
#include <limits>


using namespace xsd::cxx::tree;  // for parse<>
using namespace xml_schema;

SimulationConfigReader::SimulationConfigReader(std::istream& in, bool validate) {
    // Determine flags: if validate==false, pass dont_validate, else default
    xsd::cxx::tree::flags flags_;
    if (validate) {
        flags_ = xsd::cxx::tree::flags();            // default (validation ON)
    }
    else {
        flags_ = xsd::cxx::tree::flags::dont_validate; // validation OFF
    }

    try {
        _root = molsim::MolSimConfig(in, flags_);
    }
    catch (const xml_schema::exception& e) {
        std::cerr << "Detailed XSD error: " << e.what() << std::endl;
        throw std::runtime_error(std::string("XML parse/validation error: ")
                                 + e.what());
    }
}

double SimulationConfigReader::getEndTime() const {
    // Navigate: _root->SimulationParameters().EndTime()
    return _root->SimulationParameters().EndTime();
}

double SimulationConfigReader::getDeltaT() const {
    return _root->SimulationParameters().DeltaT();
}

double SimulationConfigReader::getrl() const {
    const auto& sp = _root->SimulationParameters();
    if (sp.rl().present()) {
        return sp.rl().get();
    }
    return 0.0;
}

double SimulationConfigReader::getrc() const {
    const auto& sp = _root->SimulationParameters();
    if (sp.rc().present()) {
        return sp.rc().get();
    }
    return 0.0;
}

bool SimulationConfigReader::getNoOutput() const {
    // NoOutput is optional; use “specified()” check
    const molsim::SimulationParametersType& sp = _root->SimulationParameters();
    if (sp.NoOutput().present()) {
        return sp.NoOutput().get();
    }
    return false;
}

bool SimulationConfigReader::getApplySmoothedLJ() const {
    const molsim::SimulationParametersType& sp = _root->SimulationParameters();
    if (sp.ApplySmoothedLJ().present()) {
        return sp.ApplySmoothedLJ();
    }
    return false;
}

std::array<double, 3> SimulationConfigReader::getDomainSize() const {
    const auto& ds = _root->DomainSize();
    return { ds.X(), ds.Y(), ds.Z() };
}

double SimulationConfigReader::getCutoffRadius() const {
    return _root->CutoffRadius();
}

std::map<std::string, std::string> SimulationConfigReader::getBoundaryConditions() const {
    // Older planar inputs specify only the X and Y faces.
    std::map<std::string, std::string> result{{"front", "outflow"}, {"back", "outflow"}};
    const auto& bcList = _root->BoundaryConditions().BoundaryCondition();
    for (const auto& bc : bcList) {
        result[bc.Direction()] = bc.Type();
    }
    return result;
}

std::vector<Cuboid> SimulationConfigReader::getCuboids() const {
    std::vector<Cuboid> out;
    if (!_root->Cuboids().present()) return out;

    const molsim::CuboidListType& list = _root->Cuboids().get();




    for (const molsim::CuboidType& ct : list.Cuboid()) {
        Cuboid c;
        c.originX    = ct.X();
        c.originY    = ct.Y();
        c.originZ    = ct.Z();
        c.N1         = ct.N1();
        c.N2         = ct.N2();
        c.N3         = ct.N3();
        c.h          = ct.H();
        c.m          = ct.M();
        c.vx         = ct.Vx();
        c.vy         = ct.Vy();
        c.vz         = ct.Vz();
        c.thermalVel = ct.ThermalVel();
        c.sigma      = ct.Sigma();
        c.epsilon    = ct.Epsilon();
        c.type = ct.Type();
        c.isMembrane = ct.IsMembrane().present() ? ct.IsMembrane().get() : false;
        out.push_back(c);
    }
    return out;
}

std::vector<Disc> SimulationConfigReader::getDiscs() const {
    std::vector<Disc> out;
    if (!_root->Discs().present()) return out;

    const molsim::DiscListType& list = _root->Discs().get();
    for (const molsim::DiscType& d : list.Disc()) {
        Disc disc;
        disc.centerX = d.CenterX();
        disc.centerY = d.CenterY();
        disc.radius  = d.Radius();
        disc.h       = d.H();
        disc.m       = d.M();
        disc.vx      = d.Vx();
        disc.vy      = d.Vy();
        disc.thermalVel = d.ThermalVel();
        disc.sigma = d.Sigma();
        disc.epsilon = d.Epsilon();
        disc.type = d.Type();
        out.push_back(disc);
    }
    return out;
}

std::vector<Particle> SimulationConfigReader::getParticles() const {
    std::vector<Particle> out;
    // Particles() is an optional<ParticleListType>
    if (! _root->Particles().present())
        return out;

    const auto& list = _root->Particles().get();
    for (const auto& pxml : list.Particle()) {
        // build a Particle from the XML fields
        std::array<double,3> pos  = { pxml.X(),  pxml.Y(),  pxml.Z() };
        std::array<double,3> vel  = { pxml.Vx(), pxml.Vy(), pxml.Vz() };
        double mass = pxml.Mass();
        int type = static_cast<int>(pxml.Type());
        int state = pxml.State();
        double sigma = pxml.Sigma();
        double epsilon = pxml.Epsilon();
        Particle p(pos, vel, mass, sigma, epsilon, type, state);

        // restore forces
        p.getF()[0]    = pxml.Fx();
        p.getF()[1]    = pxml.Fy();
        p.getF()[2]    = pxml.Fz();
        p.getOldF()[0] = pxml.OldFx();
        p.getOldF()[1] = pxml.OldFy();
        p.getOldF()[2] = pxml.OldFz();


        out.push_back(std::move(p));
    }
    return out;
}


ThermostatConfig SimulationConfigReader::getThermostatConfig() const
{
    ThermostatConfig cfg;                     // Default-Werte (alle 0/NaN)

    const auto& sp = _root->SimulationParameters();
    if (!sp.Thermostat().present())           // <Thermostat/> fehlt → fertig
        return cfg;

    const auto& th = sp.Thermostat().get();

    /* -------- optionale Felder sauber abfragen -------- */
    if (th.Tinit().present())                 // <Tinit>
        cfg.T_init = th.Tinit().get();        //  ^^^^^^^^^  Wert herausziehen

    if (th.Target().present())                // <Target>   (T_target)
        cfg.T_target = th.Target().get();

    if (th.DeltaT().present())                // <DeltaT>
        cfg.dT_max = th.DeltaT().get();

    if (th.Gradual().present())               // <Gradual> (bool)
        cfg.gradual = th.Gradual().get();

    if (th.BrownianInit().present())          // <BrownianInit> (bool)
        cfg.brownianInit = th.BrownianInit().get();

    /* -------- required Element -------- */
    cfg.n_step = static_cast<std::size_t>(th.Nthermostat()); // <Nthermostat>

    return cfg;
}

double SimulationConfigReader::getGravitationalConstant() const {
    const auto& sp = _root->SimulationParameters();
    // If element was explicitly present, use it; otherwise default(0) kicks in
    if (sp.GravitationalConstant().present())
        return sp.GravitationalConstant().get();
    // Not present → default="0" from the schema
    return 0.0;
}

double SimulationConfigReader::getStartTime() const {
    const auto& sp = _root->SimulationParameters();
    if (sp.StartTime().present()) {
        return sp.StartTime().get();
    }
    // default="0" in XSD also means if omitted, semantic zero:
    return 0.0;
}

bool SimulationConfigReader::getApplyMembraneForces() const {
    const auto& sp = _root->SimulationParameters();
    if (sp.ApplyMembraneForces().present()) {
        return sp.ApplyMembraneForces().get();
    }
    return false;  // Default = false
}

double SimulationConfigReader::getr0() const {
    const auto& sp = _root->SimulationParameters();
    if (sp.r0().present()) {
        return sp.r0().get();
    }
    return 0.0;
}

int SimulationConfigReader::getk() const {
    const auto& sp = _root->SimulationParameters();
    if (sp.k().present()) {
        return sp.k().get();
    }
    return 0;
}

PullConfig SimulationConfigReader::getPullConfig() const {
    PullConfig cfg;
    const auto& sp = _root->SimulationParameters();
    if (!sp.Pull().present()) return cfg;

    const auto& pull = sp.Pull().get();
    cfg.present   = true;
    cfg.forceZ    = pull.forceZ();
    cfg.startStep = pull.startStep();
    cfg.endStep   = pull.endStep();

    for (const auto& px : pull.Particle()) {
        cfg.nodes.emplace_back(px.i(), px.j());
    }
    return cfg;
}
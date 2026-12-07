/*
 * Particle.cpp
 *
 *  Created on: 23.02.2010
 *      Author: eckhardw
 */

#include "Particle.h"
#include <atomic>
#include <iostream>
#include "utils/ArrayUtils.h"
#include <spdlog/spdlog.h>

Particle::Particle(int type_arg, int state_arg) {
  type = type_arg;
  state = state_arg;
  SPDLOG_TRACE("Particle generated!");
  f = {0., 0., 0.};
  old_f = {0., 0., 0.};
}

// Todo: maybe use initializater list instead of copy?
Particle::Particle(std::array<double, 3> x_arg, std::array<double, 3> v_arg,
                   double m_arg,  double sigma_in, double epsilon_in, int type_arg, int state_arg) {
  x = x_arg;
  v = v_arg;
  m = m_arg;
  type = type_arg;
  state = state_arg;
  f = {0., 0., 0.};
  old_f = {0., 0., 0.};
  sigma = sigma_in;
  epsilon = epsilon_in;
  SPDLOG_TRACE("Particle generated!");
}

// destruction logging removed because logger is not active at the End anymore and not really necessary here
Particle::~Particle() = default;

std::array<double, 3> &Particle::getX() { return x; }

std::array<double, 3> &Particle::getV() { return v; }

std::array<double, 3> &Particle::getF() { return f; }

std::array<double, 3> &Particle::getOldF() { return old_f; }

const std::array<double, 3>& Particle::getX() const { return x; }

const std::array<double, 3>& Particle::getV() const { return v; }

const std::array<double, 3>& Particle::getF() const { return f; }

const std::array<double, 3>& Particle::getOldF() const { return old_f; }

double &Particle::getM() { return m; }

double Particle::getM() const {
    return m;
}

int Particle::getType() const { return type; }

int Particle::getState() const { return state; }

double Particle::getSigma() const {
  return sigma;
}

double Particle::getEpsilon() const {
  return epsilon;
}
std::string Particle::toString() const {
  std::stringstream stream;

  stream << "Particle: X:" << x << " v: " << v << " f: " << f
         << " old_f: " << old_f << " type: " << type;
  return stream.str();
}

bool Particle::operator==(Particle &other) {
  return x == other.x && v == other.v && f == other.f &&
         type == other.type && m == other.m && old_f == other.old_f;
}

std::ostream &operator<<(std::ostream &stream, Particle &p) {
  stream << p.toString();
  return stream;
}

void Particle::setMembraneGridPosition(int i, int j) {
    static std::atomic<MembraneId> next_id{1};
    if (membrane_id == 0) {
        membrane_id = next_id.fetch_add(1, std::memory_order_relaxed);
    }
    membrane_i = i;
    membrane_j = j;
}

std::pair<int,int> Particle::getMembraneGridPosition() const {
    return {membrane_i, membrane_j};
}


Particle::MembraneId Particle::getMembraneId() const {
  return membrane_id;
}

void Particle::addNeighbor(const Particle& particle) {
  neighbor_ids.push_back(particle.getMembraneId());
}

const std::vector<Particle::MembraneId>& Particle::getNeighborIds() const {
  return neighbor_ids;
}

bool Particle::isDiagonalNeighbor(const Particle& other) const {
  return membrane_i != other.membrane_i && membrane_j != other.membrane_j;
}


/*
 * Particle.h
 *
 *  Created on: 23.02.2010
 *      Author: eckhardw
 */

#pragma once

#include <array>
#include <cstdint>
#include <string>
#include <utility>
#include <vector>

class Particle {
public:
  using MembraneId = std::uint64_t;

private:
  /**
   * Position of the particle
   */
  std::array<double, 3> x;

  /**
   * Velocity of the particle
   */
  std::array<double, 3> v;

  /**
   * Force effective on this particle
   */
  std::array<double, 3> f;

  /**
   * Force which was effective on this particle
   */
  std::array<double, 3> old_f;

  // IDs follow membrane particles through cell rebuilds. Zero denotes a free particle.
  MembraneId membrane_id = 0;
  std::vector<MembraneId> neighbor_ids;

  /**
   * Mass of this particle
   */
  double m;

 /**
  * Lennard Jones parameters of the particle
  */

  double sigma;
  double epsilon;

  /**
   * Type of the particle. Use it for whatever you want (e.g. to separate
   * molecules belonging to different bodies, matters, and so on)
   */
  int type;

  /**
   * State of the particle: 0 normal 1 ghost 2 mirrored (periodic)
   */
  int state;

    int membrane_i = -1;

    int membrane_j = -1;

public:
  explicit Particle(int type = 0, int state = 0);

  Particle(const Particle&) = default;
  Particle(Particle&&) noexcept = default;
  Particle& operator=(const Particle&) = default;
  Particle& operator=(Particle&&) noexcept = default;

  Particle(
      // for visualization, we need always 3 coordinates
      // -> in case of 2d, we use only the first and the second
      std::array<double, 3> x_arg, std::array<double, 3> v_arg, double m_arg, double sigma_in, double epsilon_in,
      int type = 0, int state = 0);

  virtual ~Particle();


  std::array<double, 3> &getX();

  std::array<double, 3> &getV();

  std::array<double, 3> &getF();

  std::array<double, 3> &getOldF();


  double getSigma() const;

  double getEpsilon() const;

  const std::array<double, 3>& getX() const;

  const std::array<double, 3>& getV() const;

  const std::array<double, 3>& getF() const;

  const std::array<double, 3>& getOldF() const;

  double &getM();

  double getM() const;

  int getType() const;

  int getState() const;

  bool operator==(Particle &other);

  std::string toString() const;

  void setMembraneGridPosition(int i, int j);

  std::pair<int, int> getMembraneGridPosition() const;

  MembraneId getMembraneId() const;
  void addNeighbor(const Particle& particle);
  const std::vector<MembraneId>& getNeighborIds() const;
  bool isDiagonalNeighbor(const Particle& other) const;
};

std::ostream &operator<<(std::ostream &stream, Particle &p);

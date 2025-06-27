/*
 * Particle.h
 *
 *  Created on: 23.02.2010
 *      Author: eckhardw
 */

#pragma once

#include <array>
#include <string>

class Particle {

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

public:
  explicit Particle(int type = 0, int state = 0);

  Particle(const Particle &other);

  Particle(
      // for visualization, we need always 3 coordinates
      // -> in case of 2d, we use only the first and the second
      std::array<double, 3> x_arg, std::array<double, 3> v_arg, double m_arg, double sigma_in, double epsilon_in,
      int type = 0, int state = 0);

  virtual ~Particle();

  // removed const so particles are not read only anymore (relevant for calculations in MolSim)
  inline std::array<double, 3> &getX();

  inline std::array<double, 3> &getV();

  inline std::array<double, 3> &getF();

  inline std::array<double, 3> &getOldF();


  inline double getSigma() const;

  inline double getEpsilon() const;

  inline const std::array<double, 3>& getX() const;

  inline const std::array<double, 3>& getV() const;

  inline const std::array<double, 3>& getF() const;

  inline const std::array<double, 3>& getOldF() const;

  inline double &getM();

  inline double getM() const;

  inline int getType() const;

  inline int getState() const;

  bool operator==(Particle &other);

  std::string toString() const;
};

std::ostream &operator<<(std::ostream &stream, Particle &p);

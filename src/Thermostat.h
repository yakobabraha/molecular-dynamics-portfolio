#pragma once

#include "ParticleContainer.h"
#include <limits>

/// @brief Configuration structure for a velocity-scaling thermostat.
///
/// Holds all user-configurable parameters needed to control temperature
/// using direct or gradual velocity rescaling, and optionally Brownian initialization.
struct ThermostatConfig {
    /// Initial temperature (used for Brownian initialization if enabled).
    double T_init = 0.0;

    /// Target temperature for thermostat rescaling.
    double T_target = std::numeric_limits<double>::quiet_NaN();

    /// Frequency of thermostat application (every n_step steps).
    std::size_t n_step = 0;

    /// Maximum allowed change in temperature per thermostat application (for gradual scaling).
    double dT_max = std::numeric_limits<double>::infinity();

    /// Whether to use gradual velocity scaling instead of direct rescaling.
    bool gradual = false;

    /// Whether to initialize particle velocities using Maxwell-Boltzmann distribution at T_init.
    bool brownianInit = false;
};

/// @brief Thermostat that adjusts particle velocities to control system temperature.
///
/// Supports direct and gradual velocity scaling as well as Brownian motion initialization.
/// The operator() applies velocity rescaling periodically, depending on the configuration.
class VelocityScalingThermostat {
public:
    /// @brief Constructs a thermostat with the given configuration.
    /// @param cfg Configuration parameters (target temperature, interval, scaling behavior, etc.).
    explicit VelocityScalingThermostat(ThermostatConfig cfg) : cfg_(cfg) {}

    /**
     * @brief Applies the thermostat at the given simulation step, if configured to do so.
     *
     * This function performs velocity scaling every `n_step` steps to maintain the target temperature.
     * If gradual scaling is enabled, the temperature is only adjusted by at most `dT_max`.
     *
     * @param container The particle container whose velocities are to be adjusted.
     * @param step      Current simulation step.
     */
    void operator()(ParticleContainer& container, std::size_t step) const;

    /**
     * @brief Initializes particle velocities using a Maxwell-Boltzmann distribution at T_init.
     *
     * This method applies a "Brownian kick" to assign randomized velocities corresponding to the
     * initial temperature `T_init`, simulating thermal equilibrium at startup.
     *
     * @param container The particle container to initialize.
     */
    void brownianKick(ParticleContainer& container) const;

private:
    /// @brief Computes the current instantaneous temperature of the particle system.
    ///
    /// @param container The particle container.
    /// @return Current temperature based on kinetic energy.
    double currentTemperature(ParticleContainer& container) const;
    /// Internal configuration.
    ThermostatConfig cfg_;
};

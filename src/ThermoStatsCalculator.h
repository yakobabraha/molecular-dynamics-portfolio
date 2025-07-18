// ThermoStatsCalculator.h
#pragma once

#include "ParticleContainer.h"
#include <vector>
#include <array>

/**
 * @class ThermoStatsCalculator
 * @brief Computes thermodynamic observables: diffusion and RDF.
 *
 *  – Diffusion Var(t) = (1/N) ∑i ||x_i(t) − x_i(t₀)||², where t₀ is the
 *    previous measurement time.  Correctly accounts for periodic crossings.
 *
 *  – Radial distribution function g(r) in [0, r_max) with bin width δr:
 *    g(r_i) = hist[i] / (N · ρ · shellVolume_i), using minimum‐image distances.
 */
class ThermoStatsCalculator {
public:
    /**
     * @brief Construct with periodic box lengths.
     * @param Lx  Box length in x
     * @param Ly  Box length in y
     * @param Lz  Box length in z
     */
    ThermoStatsCalculator(double Lx, double Ly, double Lz);

    /**
     * @brief Measure “diffusion” Var(t) = 1/N ∑ ||Δx_i||² and then reset the
     *        reference positions to the current ones.
     * @param container  Holds current particle positions
     * @return Var(t)
     */
    double computeDiffusion(ParticleContainer& container);

    /**
     * @brief Compute g(r) up to rMax with bin width dr.
     * @param container  Holds current particle positions
     * @param rMax       Maximum distance to histogram
     * @param dr         Bin width
     * @return A vector of length floor(rMax/dr) giving g(r) at r = (i+½)·dr
     */
    std::vector<double> computeRDF(ParticleContainer& container,
                                   double rMax,
                                   double dr);

private:
    double Lx, Ly, Lz;
    std::vector<std::array<double,3>> refPos;
};

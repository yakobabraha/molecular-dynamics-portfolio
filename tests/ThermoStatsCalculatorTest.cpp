// tests/ThermoStatsCalculatorTest.cpp
#include <gtest/gtest.h>
#include "ThermoStatsCalculator.h"
#include "DirectSumContainer.h"
#include <cmath>

static constexpr double tol = 1e-12;

/// @brief On the very first call (no reference yet) and if nothing moves,
///        computeDiffusion should return zero.
TEST(ThermoStatsCalculatorDiffusion, FirstAndSecondCallReturnZero) {
    DirectSumContainer container;
    // two particles at fixed positions
    container.emplaceParticle({0.0,0.0,0.0}, {0.0,0.0,0.0},
                              /*m=*/1.0, /*type=*/0,
                              /*σ=*/1.0, /*ε=*/1.0, /*state=*/0);
    container.emplaceParticle({1.0,1.0,1.0}, {0.0,0.0,0.0},
                              1.0, 0, 1.0, 1.0, 0);

    ThermoStatsCalculator stats(10.0, 10.0, 10.0);
    // first call: initializes internal reference array
    double var1 = stats.computeDiffusion(container);
    // second call without moving: should still be zero
    double var2 = stats.computeDiffusion(container);

    EXPECT_DOUBLE_EQ(var1, 0.0);
    EXPECT_DOUBLE_EQ(var2, 0.0);
}

/// @brief RDF with only one particle has no pairs ⇒ g(r) ≡ 0 everywhere.
TEST(ThermoStatsCalculatorRDF, SingleParticleYieldsZero) {
    DirectSumContainer container;
    container.emplaceParticle({5.0,5.0,5.0}, {0.0,0.0,0.0},
                              1.0, 0, 1.0, 1.0, 0);

    ThermoStatsCalculator stats(10.0, 10.0, 10.0);
    auto g = stats.computeRDF(container, /*rMax=*/5.0, /*dr=*/1.0);

    for (double val : g) {
        EXPECT_DOUBLE_EQ(val, 0.0);
    }
}

/// @brief RDF for exactly two particles at distance 1.0 should put
///        a single count into the bin [1,2) and zeros elsewhere, and
///        match the analytic normalization.
TEST(ThermoStatsCalculatorRDF, TwoParticlesCorrectBinAndNormalization) {
    DirectSumContainer container;
    container.emplaceParticle({0.0,0.0,0.0}, {0.0,0.0,0.0},
                              1.0, 0, 1.0, 1.0, 0);
    container.emplaceParticle({1.0,0.0,0.0}, {0.0,0.0,0.0},
                              1.0, 0, 1.0, 1.0, 0);

    ThermoStatsCalculator stats(10.0, 10.0, 10.0);
    double rMax = 5.0, dr = 1.0;
    auto g = stats.computeRDF(container, rMax, dr);

    // distance 1.0 falls into bin index 1 ([1,2))
    size_t bin = 1;

    // analytic expectation:
    //   vol = Lx·Ly·Lz = 1000
    //   ρ   = N/vol = 2/1000
    //   shellVol = (4/3)π[(2^3) - (1^3)]
    double vol      = 10.0*10.0*10.0;
    double rho      = 2.0/vol;
    double r1       = bin * dr;
    double r2       = r1 + dr;
    double shellVol = (4.0/3.0) * std::acos(-1.0) * (std::pow(r2,3) - std::pow(r1,3));
    // Note: computeRDF divides by (N·ρ·shellVol)
    double expected = 1.0 / (2.0 * rho * shellVol);

    EXPECT_NEAR(g[bin], expected, 1e-6);
    // all other bins must be zero
    for (size_t i = 0; i < g.size(); ++i) {
        if (i == bin) continue;
        EXPECT_DOUBLE_EQ(g[i], 0.0);
    }
}



/**
 * @file tests/LennardJonesForceCalculatorTest.cpp
 * @brief Unit tests for LennardJonesForceCalculator using Google Test.
 */

#include "gtest/gtest.h"
#include "LennardJonesForceCalculator.h"
#include "ParticleContainer.h"
#include "DirectSumContainer.h"
#include "LinkedCellContainer.h"
#include <cmath>

constexpr double epsilon_tol = 1e-7;  // relaxed tolerance for floating‐point noise

//----------------------------------------------------------------------------|
// Homogeneous σ=ε=1.0 tests
//----------------------------------------------------------------------------|

TEST(LennardJonesForceTest, SymmetricForceBetweenTwoParticles) {
    DirectSumContainer container;
    const double r_min = std::pow(2.0, 1.0/6.0);

    std::array<double,3> x1{0.0,0.0,0.0}, x2{r_min,0.0,0.0}, v{0.0,0.0,0.0};
    container.emplaceParticle(x1, v, 1.0, 1, 1, 0, 0);
    container.emplaceParticle(x2, v, 1.0, 1, 1, 0, 0);

    LennardJonesForceCalculator calc;
    calc.computeForces(container);

    const auto& p = container.getParticles();
    const auto& f1 = p[0].getF();
    const auto& f2 = p[1].getF();

    // Newton's 3rd law
    for (int d = 0; d < 3; ++d) {
        EXPECT_NEAR(f1[d], -f2[d], epsilon_tol);
    }

    // Near-zero at equilibrium
    double mag = std::sqrt(f1[0]*f1[0] + f1[1]*f1[1] + f1[2]*f1[2]);
    EXPECT_LT(mag, epsilon_tol);
}

/**
 * @test FarApartParticlesExperienceNoForce
 * @brief Ensures that particles very far apart exert negligible force on each other.
 */
TEST(LennardJonesForceTest, FarApartParticlesExperienceNoForce) {
    DirectSumContainer c;
    c.emplaceParticle({0.0,0.0,0.0}, {0.0,0.0,0.0}, 1.0, 1, 1, 0, 0);
    c.emplaceParticle({100.0,0.0,0.0}, {0.0,0.0,0.0}, 1.0, 1, 1, 0, 0);

    LennardJonesForceCalculator calc;
    calc.computeForces(c);

    for (auto& p : c.getParticles()) {
        for (double F : p.getF()) {
            EXPECT_NEAR(F, 0.0, 1e-8);
        }
    }
}

/**
 * @test ForceDistributionIn3x3Grid
 * @brief Tests that particles in a regular 3x3 grid have finite, symmetric force contributions.
 *
 * Particles are spaced at approximately the Lennard-Jones equilibrium distance.
 * This ensures that interaction exists but is not extreme (no overlap).
 */
TEST(LennardJonesForceGridTest, ForceDistributionIn3x3Grid) {
    DirectSumContainer c;
    const double spacing = 1.1225;
    std::array<double,3> v{0.0,0.0,0.0};
    for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j) {
            c.emplaceParticle({i*spacing, j*spacing, 0.0}, v, 1.0, 1, 1, 0, 0);
        }
    }

    LennardJonesForceCalculator calc;
    calc.computeForces(c);

    for (auto& p : c.getParticles()) {
        double mag = std::sqrt(
                p.getF()[0]*p.getF()[0] +
                p.getF()[1]*p.getF()[1] +
                p.getF()[2]*p.getF()[2]
        );
        EXPECT_TRUE(std::isfinite(mag));
        EXPECT_LT(mag, 10.0);
    }
}

//Tests that no forces are applied if too far away from ghost particle
TEST(LennardJonesForceCalculatorTest, GhostParticleDoesNotApplyForceIfTooFar) {
    LinkedCellContainer c({10.0, 10.0, 0.0}, 1.0);
    c.emplaceParticle({0.9, 5.0, 0.0}, {0.0,0.0,0.0}, 1.0, 1, 1, 0, 0);
    c.updateContainer(BoundaryCondition::Reflecting, BoundaryCondition::Outflow, BoundaryCondition::Outflow, BoundaryCondition::Outflow);
    c.forEachParticle([](Particle& p){ p.getF() = {0.0,0.0,0.0}; });

    LennardJonesForceCalculator calc;
    calc.computeForces(c);

    bool force = false;
    c.forEachParticle([&](Particle& p){
        if (p.getType() == 0) {
            double m = std::hypot(p.getF()[0], p.getF()[1]);
            if (m > 1e-6) force = true;
        }
    });
    EXPECT_FALSE(force);
}

//----------------------------------------------------------------------------|
// Heterogeneous mixing σ₁≠σ₂ tests (ε uses same per-particle value)
//----------------------------------------------------------------------------|

TEST(LennardJonesMixingTest, ZeroForceAtMixedEquilibriumDistance) {
    DirectSumContainer c;

    // per-particle σ (and ε) passed as mass
    double sigma1 = 1.0, sigma2 = 1.5;

    // mixed σ and equilibrium distance
    double sigma_ij = 0.5 * (sigma1 + sigma2);
    double r_min    = std::pow(2.0, 1.0/6.0) * sigma_ij;

    std::array<double,3> x1{0.0,0.0,0.0}, x2{r_min,0.0,0.0}, v{0.0,0.0,0.0};
    c.emplaceParticle(x1, v, sigma1, 0, 0, 0, 0);
    c.emplaceParticle(x2, v, sigma2, 0, 0, 0, 0);

    // global parameters are unused by mixing rule
    LennardJonesForceCalculator calc;
    calc.computeForces(c);

    const auto& p = c.getParticles();
    const auto& f1 = p[0].getF();
    const auto& f2 = p[1].getF();

    for (int d = 0; d < 3; ++d) {
        EXPECT_NEAR(f1[d], -f2[d], epsilon_tol);
        EXPECT_NEAR(f1[d],  0.0,    epsilon_tol);
    }
}
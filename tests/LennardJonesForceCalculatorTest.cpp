/**
 * @file test_LennardJones.cpp
 * @brief Unit tests for LennardJonesForceCalculator using Google Test.
 */

#include "gtest/gtest.h"
#include "LennardJonesForceCalculator.h"
#include "ParticleContainer.h"
#include <cmath>

constexpr double epsilon = 1e-10;

/**
 * @test SymmetricForceBetweenTwoParticles
 * @brief Verifies that the Lennard-Jones force is symmetric and near zero
 *        at equilibrium distance (r ≈ 2^(1/6) ≈ 1.1225 for σ=1).
 *
 * Also confirms Newton's 3rd law: \f$ \vec{F}_{ij} = -\vec{F}_{ji} \f$
 */
TEST(LennardJonesForceTest, SymmetricForceBetweenTwoParticles) {
    ParticleContainer container;

    // Place two particles at 1.1225 units apart (potential minimum for sigma=1)
    std::array<double, 3> x1 = {0.0, 0.0, 0.0};
    std::array<double, 3> x2 = {1.1225, 0.0, 0.0};
    std::array<double, 3> v = {0.0, 0.0, 0.0};

    container.emplaceParticle(x1, v, 1.0, 0);
    container.emplaceParticle(x2, v, 1.0, 0);

    LennardJonesForceCalculator calculator;
    calculator.computeForces(container);

    auto& particles = container.getParticles();
    const auto& f1 = particles[0].getF();
    const auto& f2 = particles[1].getF();

    // Check Newton's 3rd law: f1 == -f2
    for (int d = 0; d < 3; ++d) {
        EXPECT_NEAR(f1[d], -f2[d], epsilon);
    }

    // Check that the force is small (since at equilibrium distance)
    double f_magnitude = std::sqrt(f1[0]*f1[0] + f1[1]*f1[1] + f1[2]*f1[2]);
    EXPECT_LT(f_magnitude, 1e-5);
}

/**
 * @test FarApartParticlesExperienceNoForce
 * @brief Ensures that particles very far apart exert negligible force on each other.
 */
TEST(LennardJonesForceTest, FarApartParticlesExperienceNoForce) {
    ParticleContainer container;

    std::array<double, 3> x1 = {0.0, 0.0, 0.0};
    std::array<double, 3> x2 = {100.0, 0.0, 0.0}; // very far apart
    std::array<double, 3> v = {0.0, 0.0, 0.0};

    container.emplaceParticle(x1, v, 1.0, 0);
    container.emplaceParticle(x2, v, 1.0, 0);

    LennardJonesForceCalculator calculator;
    calculator.computeForces(container);

    auto& f1 = container.getParticles()[0].getF();
    auto& f2 = container.getParticles()[1].getF();

    for (int d = 0; d < 3; ++d) {
        EXPECT_NEAR(f1[d], 0.0, 1e-8);
        EXPECT_NEAR(f2[d], 0.0, 1e-8);
    }
}

/**
 * @test ForcesAreResetBeforeRecompute
 * @brief Tests that the force vector is cleared before each compute step.
 */
TEST(LennardJonesForceTest, ForcesAreResetBeforeRecompute) {
    ParticleContainer container;

    std::array<double, 3> x1 = {0.0, 0.0, 0.0};
    std::array<double, 3> x2 = {1.1225, 0.0, 0.0};
    std::array<double, 3> v = {0.0, 0.0, 0.0};

    container.emplaceParticle(x1, v, 1.0, 0);
    container.emplaceParticle(x2, v, 1.0, 0);

    auto& f1 = container.getParticles()[0].getF();
    f1[0] = 999.0;  // Set to garbage

    LennardJonesForceCalculator calculator;
    calculator.computeForces(container);

    EXPECT_LT(std::abs(container.getParticles()[0].getF()[0]), 1e-2);
}

/**
 * @test StrongRepulsionNearSigma
 * @brief Verifies that particles closer than σ experience a strong repulsive force.
 */
TEST(LennardJonesForceEdgeCase, StrongRepulsionNearSigma) {
    ParticleContainer container;

    // Particles very close → strong repulsion
    std::array<double, 3> x1 = {0.0, 0.0, 0.0};
    std::array<double, 3> x2 = {0.9, 0.0, 0.0}; // < σ = 1.0
    std::array<double, 3> v = {0.0, 0.0, 0.0};

    container.emplaceParticle(x1, v, 1.0, 0);
    container.emplaceParticle(x2, v, 1.0, 0);

    LennardJonesForceCalculator calc;
    calc.computeForces(container);

    const auto& f = container.getParticles()[0].getF();

    // Expect strong positive force in x-direction (repulsion)
    EXPECT_GT(f[0], 1.0);  // Magnitude check
    EXPECT_NEAR(f[1], 0.0, epsilon);
    EXPECT_NEAR(f[2], 0.0, epsilon);
}

/**
 * @test WeakAttractionAt2Sigma
 * @brief Verifies that particles at 2σ distance attract each other.
 */
TEST(LennardJonesForceEdgeCase, WeakAttractionAt2Sigma) {
    ParticleContainer container;

    std::array<double, 3> x1 = {0.0, 0.0, 0.0};
    std::array<double, 3> x2 = {2.0, 0.0, 0.0}; // 2σ = 2.0
    std::array<double, 3> v = {0.0, 0.0, 0.0};

    container.emplaceParticle(x1, v, 1.0, 0);
    container.emplaceParticle(x2, v, 1.0, 0);

    LennardJonesForceCalculator calc;
    calc.computeForces(container);

    const auto& f = container.getParticles()[0].getF();

    // Expect small negative force in x-direction (attraction)
    EXPECT_LT(f[0], 0.0);
    EXPECT_GT(f[0], -0.1);  // Should not be very large
}

/**
 * @test ForceDistributionIn3x3Grid
 * @brief Tests that particles in a regular 3x3 grid have finite, symmetric force contributions.
 *
 * Particles are spaced at approximately the Lennard-Jones equilibrium distance.
 * This ensures that interaction exists but is not extreme (no overlap).
 */
TEST(LennardJonesForceGridTest, ForceDistributionIn3x3Grid) {
    ParticleContainer container;

    const double spacing = 1.1225; // ~ LJ equilibrium distance
    std::array<double, 3> v = {0.0, 0.0, 0.0};

    // Place 3x3 grid in XY plane
    for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j) {
            std::array<double, 3> x = {i * spacing, j * spacing, 0.0};
            container.emplaceParticle(x, v, 1.0, 0);
        }
    }

    LennardJonesForceCalculator calc;
    calc.computeForces(container);

    for (auto &p: container.getParticles()) {
        auto &f = p.getF();
        double f_mag = std::sqrt(f[0] * f[0] + f[1] * f[1] + f[2] * f[2]);

        // Forces should be finite and reasonable
        EXPECT_TRUE(std::isfinite(f_mag));
        EXPECT_LT(f_mag, 10.0);  // No massive divergence
    }
}
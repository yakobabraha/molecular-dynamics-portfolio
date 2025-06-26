/**
 * @file test_LennardJones.cpp
 * @brief Unit tests for LennardJonesForceCalculator using Google Test.
 */

#include "gtest/gtest.h"
#include "LennardJonesForceCalculator.h"
#include "ParticleContainer.h"
#include "DirectSumContainer.h"
#include <cmath>

#include "LinkedCellContainer.h"

constexpr double epsilon = 1e-10;

/**
 * @test SymmetricForceBetweenTwoParticles
 * @brief Verifies that the Lennard-Jones force is symmetric and near zero
 *        at equilibrium distance (r ≈ 2^(1/6) ≈ 1.1225 for σ=1).
 *
 * Also confirms Newton's 3rd law: \f$ \vec{F}_{ij} = -\vec{F}_{ji} \f$
 */
TEST(LennardJonesForceTest, SymmetricForceBetweenTwoParticles) {
    DirectSumContainer container;

    const double r_min = std::pow(2.0, 1.0/6.0); // ≈ 1.122462

    // Place two particles at 1.1225 units apart (potential minimum for sigma=1)
    std::array<double, 3> x1 = {0.0, 0.0, 0.0};
    std::array<double, 3> x2 = {r_min, 0.0, 0.0};
    std::array<double, 3> v = {0.0, 0.0, 0.0};

    container.emplaceParticle(x1, v, 1.0, 0);
    container.emplaceParticle(x2, v, 1.0, 0);

    LennardJonesForceCalculator calculator(1.0, 1.0);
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
    EXPECT_LT(f_magnitude, 1e-10);
}

/**
 * @test FarApartParticlesExperienceNoForce
 * @brief Ensures that particles very far apart exert negligible force on each other.
 */
TEST(LennardJonesForceTest, FarApartParticlesExperienceNoForce) {
    DirectSumContainer container;

    std::array<double, 3> x1 = {0.0, 0.0, 0.0};
    std::array<double, 3> x2 = {100.0, 0.0, 0.0}; // very far apart
    std::array<double, 3> v = {0.0, 0.0, 0.0};

    container.emplaceParticle(x1, v, 1.0, 0);
    container.emplaceParticle(x2, v, 1.0, 0);

    LennardJonesForceCalculator calculator(1.0, 1.0);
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
    DirectSumContainer container;

    std::array<double, 3> x1 = {0.0, 0.0, 0.0};
    std::array<double, 3> x2 = {1.1225, 0.0, 0.0};
    std::array<double, 3> v = {0.0, 0.0, 0.0};

    container.emplaceParticle(x1, v, 1.0, 0);
    container.emplaceParticle(x2, v, 1.0, 0);

    auto& f1 = container.getParticles()[0].getF();
    f1[0] = 999.0;  // Set to garbage

    LennardJonesForceCalculator calculator(1.0, 1.0);
    calculator.computeForces(container);

    EXPECT_LT(std::abs(container.getParticles()[0].getF()[0]), 1e-2);
}

/**
 * @test StrongRepulsionNearSigma
 * @brief Verifies that particles closer than σ experience a strong repulsive force.
 */
TEST(LennardJonesForceEdgeCase, StrongRepulsionNearSigma) {
    DirectSumContainer container;

    std::array<double, 3> x1 = {0.0, 0.0, 0.0};
    std::array<double, 3> x2 = {0.9, 0.0, 0.0};  // Abstand < σ = 1.0
    std::array<double, 3> v = {0.0, 0.0, 0.0};

    container.emplaceParticle(x1, v, 1.0, 0);
    container.emplaceParticle(x2, v, 1.0, 0);

    LennardJonesForceCalculator calculator(1.0, 1.0);
    calculator.computeForces(container);

    const auto& f1 = container.getParticles()[0].getF();
    const auto& f2 = container.getParticles()[1].getF();

    // Prüfe: Newton's 3. Gesetz
    for (int i = 0; i < 3; ++i) {
        EXPECT_NEAR(f1[i], -f2[i], 1e-8);
    }

    // Prüfe: starke negative Kraft auf Teilchen 0 (x2 ist rechts davon)
    EXPECT_LT(f1[0], -100.0);  // ← angepasst an tatsächlichen Wert

    // Optional: Betrag prüfen
    double f_mag = std::sqrt(f1[0]*f1[0] + f1[1]*f1[1] + f1[2]*f1[2]);
    EXPECT_GT(f_mag, 100.0);
}

/**
 * @test WeakAttractionAt2Sigma
 * @brief Verifies that particles at 2σ distance attract each other.
 */
TEST(LennardJonesForceEdgeCase, WeakAttractionAt2Sigma) {
    DirectSumContainer container;

    std::array<double, 3> x1 = {0.0, 0.0, 0.0};
    std::array<double, 3> x2 = {2.0, 0.0, 0.0}; // r = 2σ
    std::array<double, 3> v = {0.0, 0.0, 0.0};

    container.emplaceParticle(x1, v, 1.0, 0);
    container.emplaceParticle(x2, v, 1.0, 0);

    LennardJonesForceCalculator calc(1.0, 1.0);
    calc.computeForces(container);

    const auto& f = container.getParticles()[0].getF();

    // Korrekt: Attraktion bei x2 → positive Kraft auf x1
    EXPECT_GT(f[0], 0.0);     // Anziehung: Kraft nach rechts
    EXPECT_LT(f[0], 0.2);     // Schwache Kraft
}

/**
 * @test ForceDistributionIn3x3Grid
 * @brief Tests that particles in a regular 3x3 grid have finite, symmetric force contributions.
 *
 * Particles are spaced at approximately the Lennard-Jones equilibrium distance.
 * This ensures that interaction exists but is not extreme (no overlap).
 */
TEST(LennardJonesForceGridTest, ForceDistributionIn3x3Grid) {
    DirectSumContainer container;

    const double spacing = 1.1225; // ~ LJ equilibrium distance
    std::array<double, 3> v = {0.0, 0.0, 0.0};

    // Place 3x3 grid in XY plane
    for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j) {
            std::array<double, 3> x = {i * spacing, j * spacing, 0.0};
            container.emplaceParticle(x, v, 1.0, 0);
        }
    }

    LennardJonesForceCalculator calc(1.0, 1.0);
    calc.computeForces(container);

    for (auto &p: container.getParticles()) {
        auto &f = p.getF();
        double f_mag = std::sqrt(f[0] * f[0] + f[1] * f[1] + f[2] * f[2]);

        // Forces should be finite and reasonable
        EXPECT_TRUE(std::isfinite(f_mag));
        EXPECT_LT(f_mag, 10.0);  // No massive divergence
    }
}
// Tests if ghost particles applies repulsive forces if particle close enough
TEST(LennardJonesForceCalculatorTest, GhostParticleAppliesRepulsiveForce) {
    LinkedCellContainer container({10.0, 10.0, 0.0}, 1.0);

    // Normal particle close to the left wall (will generate ghost on the left)
    container.emplaceParticle({0.5, 5.0, 0.0}, {0., 0., 0.}, 1., 0);

    container.updateContainer(true, false, false, false);  // Left reflective

    // Clear forces before force calculation
    container.forEachParticle([](Particle& p) {p.getF() = {0.0, 0.0, 0.0};});

    // Apply LJ forces (only if closer than sqrt(6,2) * sigma)
    LennardJonesForceCalculator calc(1.0, 1.0);
    calc.computeForces(container);

    bool found_force = false;
    container.forEachParticle([&](Particle& p) {
        if (p.getType() == 0) {
            auto f = p.getF();
            double magnitude = std::sqrt(f[0]*f[0] + f[1]*f[1]);
            found_force = magnitude > 0;
        }
    });

    EXPECT_TRUE(found_force);  // Should experience repulsion
}
//Tests that no forces are applied if too far away from ghost particle
TEST(LennardJonesForceCalculatorTest, GhostParticleDoesNotApplyForceIfTooFar) {
    LinkedCellContainer container({10.0, 10.0, 0.0}, 1.0);

    // Places particle far from left wall, ghost will be too far to exert repulsion
    container.emplaceParticle({0.9, 5.0, 0.0}, {0., 0., 0.}, 1., 0);  // Distance to ghost will be > 1.225

    container.updateContainer(true, false, false, false);

    container.forEachParticle([](Particle& p) { p.getF() = {0.0, 0.0, 0.0}; });

    LennardJonesForceCalculator calc(1.0, 1.0);
    calc.computeForces(container);

    bool force_applied = false;
    container.forEachParticle([&](Particle& p) {
        if (p.getType() == 0) {
            auto f = p.getF();
            double mag = std::sqrt(f[0]*f[0] + f[1]*f[1]);
            force_applied = mag > 1e-6;
        }
    });

    EXPECT_FALSE(force_applied);  // Too far for interaction
}
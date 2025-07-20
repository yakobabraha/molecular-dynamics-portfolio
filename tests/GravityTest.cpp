// ────────────────────────────────────────────────────────────────────────────
// tests/GravitationalForceCalculatorTest.cpp
// ────────────────────────────────────────────────────────────────────────────

#include <gtest/gtest.h>
#include "GravitationalForceCalculator.h"
#include "DirectSumContainer.h"
#include "LinkedCellContainer.h" // if you have LC support
#include "Particle.h"
#include "ParticleContainer.h"

using PC = DirectSumContainer;

/**
 * @brief Unit test to verify that the gravitational force is correctly applied to particles.
 *
 * This test initializes a single particle with known mass and zero force,
 * applies a uniform gravitational field, and checks that the resulting
 * force vector matches the expected value (F = m * g).
 */
TEST(GravitationalForceCalculatorTest, AppliesUniformGravityCorrectly) {
    Particle p;
    p.getM() = 2.0;
    p.getF() = {0.0, 0.0, 0.0};

    PC container;
    container.addParticle(p);

    std::array<double, 3> g_vector = {0.0, -9.81, 0.0};
    GravitationalForceCalculator::applyUniformGravity(container, g_vector);

    const auto& updatedP = container.getParticles()[0];
    const auto& f = updatedP.getF();

    EXPECT_DOUBLE_EQ(f[0], 0.0);
    EXPECT_DOUBLE_EQ(f[1], -19.62);  // 2.0 * -9.81
    EXPECT_DOUBLE_EQ(f[2], 0.0);
}

/**
 * @brief Ensures gravity adds on top of other existing forces like Lennard-Jones.
 */
TEST(GravitationalForceCalculatorTest, GravityAddsToLJForce) {
    Particle p;
    p.getM() = 1.0;
    p.getF() = {1.0, 2.0, 3.0};  // existing LJ force

    PC container;
    container.addParticle(p);

    std::array<double, 3> g_vector = {0.0, -9.81, 0.0};
    GravitationalForceCalculator::applyUniformGravity(container, g_vector);

    const auto& updated = container.getParticles()[0];
    const auto& f = updated.getF();

    EXPECT_DOUBLE_EQ(f[0], 1.0);
    EXPECT_DOUBLE_EQ(f[1], 2.0 - 9.81);
    EXPECT_DOUBLE_EQ(f[2], 3.0);
}

/**
 * @brief Checks that uniform gravity is correctly applied in a LinkedCellContainer.
 *
 * This test initializes one particle in a domain using linked-cell logic
 * and verifies that gravity is correctly added to its force vector.
 */
TEST(GravitationalForceCalculatorTest, AppliesGravityInLinkedCellContainer) {
    constexpr std::array<double, 3> domainSize = {10.0, 10.0, 10.0};
    constexpr double cutoff = 1.0;
    LinkedCellContainer container(domainSize, cutoff, 0);

    Particle p({1, 1, 1}, {0, 0, 0}, 1.5, 1, 1.0, 1.0, 0); // normal state particle
    container.emplaceParticle(p.getX(), p.getV(), p.getM(), p.getType(),
                               p.getSigma(), p.getEpsilon(), p.getState());

    std::array<double, 3> g_vector = {0.0, -10.0, 0.0};
    GravitationalForceCalculator::applyUniformGravity(container, g_vector);

    container.forEachParticle([](const Particle& p) {
        EXPECT_DOUBLE_EQ(p.getF()[0], 0.0);
        EXPECT_DOUBLE_EQ(p.getF()[1], -15.0); // 1.5 * -10
        EXPECT_DOUBLE_EQ(p.getF()[2], 0.0);
    });
}

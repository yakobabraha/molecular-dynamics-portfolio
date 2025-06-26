#include <DirectSumContainer.h>
#include <gtest/gtest.h>
#include "GravitationalForceCalculator.h"
#include "ParticleContainer.h"
#include "Particle.h"

TEST(GravitationalForceCalculatorTest, AppliesUniformGravityCorrectly) {
    // Create a particle with mass 2.0 and initial force {0, 0, 0}
    Particle p;
    p.getM() = 2.0;
    p.getF() = {0.0, 0.0, 0.0};

    // Create a mock container and add the particle
    DirectSumContainer container;
    container.addParticle(p);  // or equivalent method to insert particles

    // Apply gravity vector (e.g., g = (0, -9.81, 0))
    std::array<double, 3> g_vector = {0.0, -9.81, 0.0};
    GravitationalForceCalculator::applyUniformGravity(container, g_vector);

    // Get updated force
    auto& updatedP = container.getParticles()[0]; // assuming getParticles() returns std::vector<Particle>&
    auto f = updatedP.getF();

    // Expected force: F = m * g = 2.0 * (-9.81) = -19.62 in y direction
    EXPECT_DOUBLE_EQ(f[0], 0.0);
    EXPECT_DOUBLE_EQ(f[1], -19.62);
    EXPECT_DOUBLE_EQ(f[2], 0.0);
}


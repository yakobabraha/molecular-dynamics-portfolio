//
// Created by niko on 22.05.2025.
//
#include "gtest/gtest.h"
#include "CuboidGenerator.h"
#include "ParticleContainer.h"
#include "DirectSumContainer.h"
#include <cmath>
#include <unordered_set>

/**
 * @file CuboidGeneratorTest.cpp
 * @brief Unit tests for the CuboidGenerator.
 */

/**
 * @test GeneratesCorrectNumberOfParticles
 * @brief Tests that generateCuboid produces exactly N1×N2×N3 particles.
 */
TEST(CuboidGeneratorTest, GeneratesCorrectNumberOfParticles) {
DirectSumContainer container;

std::array<double, 3> origin = {0.0, 0.0, 0.0};
std::array<int, 3> dims = {3, 2, 2};  // 3×2×2 = 12
std::array<double, 3> vel = {1.0, 0.0, 0.0};
std::array<double, 3> domainSize = {3.0, 2.0, 2.0};

CuboidGenerator::generateCuboid(container, origin, dims, 1.0, 1.0, vel, 0.0, domainSize);
EXPECT_EQ(container.getParticles().size(), 12);
}

/**
 * @test ParticlesHaveCorrectPositions
 * @brief Ensures particles are placed at correct grid positions.
 */
TEST(CuboidGeneratorTest, ParticlesHaveCorrectPositions) {
DirectSumContainer container;

std::array<double, 3> origin = {1.0, 2.0, 3.0};
std::array<int, 3> dims = {2, 1, 1};  // 2 particles in x
std::array<double, 3> vel = {0.0, 0.0, 0.0};
double h = 1.5;
std::array<double, 3> domainSize = {2.0, 1.0, 1.0};

CuboidGenerator::generateCuboid(container, origin, dims, h, 1.0, vel, 0.0, domainSize);

auto& particles = container.getParticles();
ASSERT_EQ(particles.size(), 2);

EXPECT_NEAR(particles[0].getX()[0], 1.0, 1e-10);
EXPECT_NEAR(particles[1].getX()[0], 2.5, 1e-10);
}

/**
 * @test ParticlesHaveThermalVelocity
 * @brief Checks that velocity != baseVelocity when thermal > 0
 */
TEST(CuboidGeneratorTest, ParticlesHaveThermalVelocity) {
DirectSumContainer container;

std::array<double, 3> origin = {0.0, 0.0, 0.0};
std::array<int, 3> dims = {1, 1, 1};  // Single particle
std::array<double, 3> baseVelocity = {1.0, 1.0, 1.0};
std::array<double, 3> domainSize = {1.0, 1.0, 1.0};

CuboidGenerator::generateCuboid(container, origin, dims, 1.0, 1.0, baseVelocity, 0.5, domainSize);
auto& p = container.getParticles()[0];

// Check at least one component is different
bool different = false;
for (int i = 0; i < 3; ++i) {
if (std::abs(p.getV()[i] - baseVelocity[i]) > 1e-5) {
different = true;
}
}
EXPECT_TRUE(different);
}


// tests/HarmonicForceCalculatorTest.cpp

#include <gtest/gtest.h>
#include "HarmonicForceCalculator.h"
#include "DirectSumContainer.h"
#include "Particle.h"

// helper to create two particles and connect them as neighbors
void link(Particle& a, Particle& b) {
    a.addNeighbor(&b);
    b.addNeighbor(&a);
}

// Test: direct x-axis spring stretched
TEST(HarmonicForceCalculatorTest, DirectSpringStretched) {
double r0 = 1.0;
double delta = 0.2;
double k = 5.0;

DirectSumContainer container;

Particle& p0 = container.emplaceParticle({0, 0, 0}, {0, 0, 0}, 1.0, 0, 1.0, 1.0, 0);
Particle& p1 = container.emplaceParticle({r0 + delta, 0, 0}, {0, 0, 0}, 1.0, 0, 1.0, 1.0, 0);

link(p0, p1);

HarmonicForceCalculator calc(k, r0);
calc.computeForces(container);

EXPECT_NEAR(p0.getF()[0],  k * delta, 1e-12);
EXPECT_NEAR(p1.getF()[0], -k * delta, 1e-12);
EXPECT_NEAR(p0.getF()[1], 0.0, 1e-12);
EXPECT_NEAR(p0.getF()[2], 0.0, 1e-12);
}

// Test: diagonal spring at equilibrium (no force expected)
TEST(HarmonicForceCalculatorTest, DiagonalSpringEquilibrium) {
double r0 = 1.5;
double k = 2.0;
double sqrt2 = std::sqrt(2.0);
double dist = r0 * sqrt2;

DirectSumContainer container;

Particle& p0 = container.emplaceParticle({0, 0, 0}, {0, 0, 0}, 1.0, 0, 1.0, 1.0, 0);
Particle& p1 = container.emplaceParticle({r0, r0, 0}, {0, 0, 0}, 1.0, 0, 1.0, 1.0, 0);

link(p0, p1);

HarmonicForceCalculator calc(k, r0);
calc.computeForces(container);

EXPECT_NEAR(p0.getF()[0], 0.0, 1e-12);
EXPECT_NEAR(p0.getF()[1], 0.0, 1e-12);
EXPECT_NEAR(p0.getF()[2], 0.0, 1e-12);
}

// Test: diagonal spring stretched
TEST(HarmonicForceCalculatorTest, DiagonalSpringStretched) {
double r0 = 1.0;
double delta = 0.2;
double k = 3.0;

DirectSumContainer container;

Particle& p0 = container.emplaceParticle({0, 0, 0}, {0, 0, 0}, 1.0, 0, 1.0, 1.0, 0);
Particle& p1 = container.emplaceParticle({r0 + delta, r0 + delta, 0}, {0, 0, 0}, 1.0, 0, 1.0, 1.0, 0);

link(p0, p1);

HarmonicForceCalculator calc(k, r0);
calc.computeForces(container);

EXPECT_GT(std::abs(p0.getF()[0]), 0.0);
EXPECT_GT(std::abs(p0.getF()[1]), 0.0);
EXPECT_LT(p1.getF()[0], 0.0);
EXPECT_LT(p1.getF()[1], 0.0);
}

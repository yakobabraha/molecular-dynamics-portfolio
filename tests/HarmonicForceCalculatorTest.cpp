#include <gtest/gtest.h>

#include "DirectSumContainer.h"
#include "HarmonicForceCalculator.h"
#include "LinkedCellContainer.h"
#include "MembraneGenerator.h"

static void addSpringPair(DirectSumContainer& container, const std::array<double, 3>& position,
                          int neighbor_row) {
    container.emplaceParticle({0, 0, 0}, {0, 0, 0}, 1.0, 0, 1.0, 1.0, 0);
    container.emplaceParticle(position, {0, 0, 0}, 1.0, 0, 1.0, 1.0, 0);

    auto& particles = container.getParticles();
    particles[0].setMembraneGridPosition(0, 0);
    particles[1].setMembraneGridPosition(1, neighbor_row);
    particles[0].addNeighbor(particles[1]);
    particles[1].addNeighbor(particles[0]);
}

TEST(HarmonicForceCalculatorTest, DirectSpringStretched) {
    const double r0 = 1.0;
    const double delta = 0.2;
    const double k = 5.0;
    DirectSumContainer container;
    addSpringPair(container, {r0 + delta, 0, 0}, 0);

    HarmonicForceCalculator calc(k, r0);
    calc.computeForces(container);

    const auto& particles = container.getParticles();
    EXPECT_NEAR(particles[0].getF()[0], k * delta, 1e-12);
    EXPECT_NEAR(particles[1].getF()[0], -k * delta, 1e-12);
    EXPECT_DOUBLE_EQ(particles[0].getF()[1], 0.0);
    EXPECT_DOUBLE_EQ(particles[0].getF()[2], 0.0);
}

TEST(HarmonicForceCalculatorTest, DiagonalSpringEquilibrium) {
    const double r0 = 1.5;
    DirectSumContainer container;
    addSpringPair(container, {r0, r0, 0}, 1);

    HarmonicForceCalculator calc(2.0, r0);
    calc.computeForces(container);

    const auto& particles = container.getParticles();
    for (const Particle& p : particles) {
        for (double force : p.getF()) {
            EXPECT_NEAR(force, 0.0, 1e-12);
        }
    }
}

TEST(HarmonicForceCalculatorTest, DiagonalSpringStretched) {
    const double r0 = 1.0;
    const double delta = 0.2;
    const double k = 3.0;
    DirectSumContainer container;
    addSpringPair(container, {r0 + delta, r0 + delta, 0}, 1);

    HarmonicForceCalculator calc(k, r0);
    calc.computeForces(container);

    const auto& particles = container.getParticles();
    for (int axis : {0, 1}) {
        EXPECT_NEAR(particles[0].getF()[axis], k * delta, 1e-12);
        EXPECT_NEAR(particles[1].getF()[axis], -k * delta, 1e-12);
    }
}

TEST(HarmonicForceCalculatorTest, PreservesBondsAndPriorForcesAfterCellUpdate) {
    LinkedCellContainer container({10.0, 10.0, 10.0}, 2.0, 0);
    MembraneGenerator::generateMembrane(container, {1.0, 2.0, 2.0}, 2, 1, 1.0, 1.0, 1.0, 1.0, 0);
    container.forEachParticle([](Particle& p) {
        if (p.getMembraneGridPosition().first == 1) {
            p.getX()[0] = 4.5;
        }
        p.getF()[1] = -2.0;
    });

    const auto outflow = BoundaryCondition::Outflow;
    container.updateContainer(outflow, outflow, outflow, outflow, outflow, outflow);
    HarmonicForceCalculator calculator(5.0, 1.0);
    calculator.computeForces(container);

    ASSERT_EQ(container.getParticleNum(), 2u);
    container.forEachParticle([](const Particle& p) {
        const double expected = p.getMembraneGridPosition().first == 0 ? 12.5 : -12.5;
        EXPECT_DOUBLE_EQ(p.getF()[0], expected);
        EXPECT_DOUBLE_EQ(p.getF()[1], -2.0);
    }, true);
}

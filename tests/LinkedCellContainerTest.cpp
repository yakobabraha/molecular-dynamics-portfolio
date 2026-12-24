#include "LennardJonesForceCalculator.h"
#include "gtest/gtest.h"
#include "LinkedCellContainer.h"
#include "DirectSumContainer.h"
// tests if particles outside a not reflective domain are removed
TEST(LinkedCellContainerTest, RemovesParticlesOutsideDomain) {
    LinkedCellContainer container({10.0, 10.0, 1.0}, 1.0, 0);
    Particle particle_outside_right = Particle({10.9, 5.0, 0.0}, {0., 0., 0.}, 1., 5, 1, 0, 0);
    Particle particle_outside_left = Particle({-0.9, 5.0, 0.0}, {0., 0., 0.}, 1., 5, 1, 0, 0);
    container.addParticle(particle_outside_right);  // Outside right
    container.addParticle(particle_outside_left);  // Outside left
    container.emplaceParticle({5.0, 5.0, 0.0}, {0., 0., 0.}, 1., 5, 1, 0, 0);   // Inside

    particle_outside_right.getX()[0] = 10.9;
    particle_outside_left.getX()[0] = -0.9;

    container.updateContainer(BoundaryCondition::Outflow, BoundaryCondition::Outflow,
        BoundaryCondition::Outflow, BoundaryCondition::Outflow,
        BoundaryCondition::Outflow, BoundaryCondition::Outflow);  // all outflow

    int particle_count = 0;
    container.forEachParticle([&particle_count](Particle& p) {
        particle_count++;
    });
    EXPECT_EQ(particle_count, 1);  // Only one remains
}
//tests if ghost particles are created for particles near the X boarder
TEST(LinkedCellContainerTest, CreatesGhostParticlesXBoundaries) {
    LinkedCellContainer container({10.0, 10.0, 1.0}, 1.0, 0);

    container.emplaceParticle({0.5, 5.0, 0.0}, {0., 0., 0.}, 1., 0, 5, 1, 0);   // Near left wall
    container.emplaceParticle({9.5, 5.0, 0.0}, {0., 0., 0.}, 1., 5, 1, 0, 0);   // Near right wall
    container.emplaceParticle({3.0, 5.0, 0.0}, {0., 0., 0.}, 1., 5, 1, 0, 0);   // Not near wall

    container.updateContainer(BoundaryCondition::Reflecting, BoundaryCondition::Reflecting,
        BoundaryCondition::Outflow, BoundaryCondition::Outflow
        , BoundaryCondition::Outflow, BoundaryCondition::Outflow);
    int particle_count = 0;
    container.forEachParticle([&particle_count](Particle& p) {
        particle_count++;
    });
    EXPECT_GE(particle_count, 5);  // 2 real + 2 ghost + 1 real
}
//tests if ghost particles are created for particles near the Y boarder
TEST(LinkedCellContainerTest, CreatesGhostParticlesYBoundaries) {
    LinkedCellContainer container({10.0, 10.0, 1.0}, 1.0, 0);

    container.emplaceParticle({5.0, 0.5, 0.0}, {0., 0., 0.}, 1., 5, 1, 0, 0);   // Near bottom wall
    container.emplaceParticle({5.0, 9.5, 0.0}, {0., 0., 0.}, 1., 5, 1, 0, 0);   // Near top wall
    container.emplaceParticle({3.0, 5.0, 0.0}, {0., 0., 0.}, 1., 5, 1, 0, 0);   // Not near a wall

    container.updateContainer(BoundaryCondition::Outflow, BoundaryCondition::Outflow,
        BoundaryCondition::Reflecting, BoundaryCondition::Reflecting,
        BoundaryCondition::Outflow, BoundaryCondition::Outflow);

    int particle_count = 0;
    container.forEachParticle([&particle_count](Particle& p) {
        particle_count++;
    });
    EXPECT_GE(particle_count, 5);  // 2 real + 2 ghost + 1 real
}
// tests if ghost particles are (not) created/ removed with mixed boundary conditions
TEST(LinkedCellContainerTest, MixedBoundaryConditions) {
    LinkedCellContainer container({10.0, 10.0, 1.0}, 1.0, 0);

    container.emplaceParticle({0.5, 0.5, 0.0}, {0., 0., 0.}, 1., 5, 1, 0, 0);  // Lower-left corner
    container.emplaceParticle({10.9, 9.5, 0.0}, {0., 0., 0.}, 1., 5, 1, 0, 0); // outside of side not reflective

    container.updateContainer(BoundaryCondition::Reflecting, BoundaryCondition::Outflow,
        BoundaryCondition::Outflow, BoundaryCondition::Reflecting,
        BoundaryCondition::Outflow, BoundaryCondition::Outflow);  // left & top reflective

    int particle_count = 0;
    container.forEachParticle([&particle_count](Particle& p) {
        particle_count++;
    });
    EXPECT_GE(particle_count, 2);  // original + 1 ghost - outside particle

}
// tests if mirrored particles are created in X direction
TEST(LinkedCellContainerTest, PeriodicBoundaryCreatesGhostsInX) {
    LinkedCellContainer container({10.0, 10.0, 1.0}, 1.0, 0);

    container.emplaceParticle({0.5, 5.0, 0.0}, {1., 0., 0.}, 1., 0, 5, 1, 0);   // Near left wall
    container.emplaceParticle({9.5, 5.0, 0.0}, {-1., 0., 0.}, 1., 0, 5, 1, 0); // Near right wall

    container.updateContainer(BoundaryCondition::Periodic, BoundaryCondition::Periodic,
                              BoundaryCondition::Outflow, BoundaryCondition::Outflow,
                              BoundaryCondition::Outflow, BoundaryCondition::Outflow);
    int particle_count = 0;
    container.forEachParticle([&particle_count](Particle& p) {
        particle_count++;
    });
    EXPECT_GE(particle_count, 4);  // 2 real + 2 ghost
}
// tests if mirrored particles are created in y direction
TEST(LinkedCellContainerTest, PeriodicBoundaryCreatesGhostsInY) {
    LinkedCellContainer container({10.0, 10.0, 1.0}, 1.0, 0);

    container.emplaceParticle({5.0, 0.5, 0.0}, {0., 1., 0.}, 1., 0, 5, 1, 0);   // Near bottom
    container.emplaceParticle({5.0, 9.5, 0.0}, {0., -1., 0.}, 1., 0, 5, 1, 0); // Near top

    container.updateContainer(BoundaryCondition::Outflow, BoundaryCondition::Outflow,
                              BoundaryCondition::Periodic, BoundaryCondition::Periodic,
                                BoundaryCondition::Outflow, BoundaryCondition::Outflow);

    int particle_count = 0;
    container.forEachParticle([&particle_count](Particle& p) {
        particle_count++;
    });
    EXPECT_GE(particle_count, 4);  // 2 original + 2 ghost
}
// tests if mirrored particles are created + corner mirrored particles
TEST(LinkedCellContainerTest, CreatesGhostParticlesDiagonalPeriodic)
{
    LinkedCellContainer container({10.0, 10.0, 10.0}, 1.0, 0);

    container.emplaceParticle({0.5, 0.5, 0.5}, {0., 0., 0.}, 1., 0, 5, 1, 0);


    container.updateContainer(BoundaryCondition::Periodic, BoundaryCondition::Periodic,
                               BoundaryCondition::Periodic, BoundaryCondition::Periodic,
                                BoundaryCondition::Periodic, BoundaryCondition::Periodic);
    int particle_count = 0;
    container.forEachParticle([&particle_count](Particle& p) {
        particle_count++;
    });
    EXPECT_GE(particle_count, 8);  // 1 original + 26 ghost
}
// tests if periodic force is applied (diagonally)
TEST(LinkedCellContainerTest, DiagonalPeriodicForce) {
    std::array<double, 3> domainSize = {10.0, 10.0, 1.0};

    double cutoff = 1.0;
    double epsilon = 1.0;
    double sigma = 1.0;

    LinkedCellContainer container(domainSize, cutoff, 0);
    LennardJonesForceCalculator forceCalculator;

    // particle in bottom-left corner
    Particle p1({0.1, 0.1}, {0.0, 0.0}, 1.0, sigma, epsilon, 0, 0);
    // particle in top-right corner, diagonally across
    Particle p2({9.9, 9.9}, {0.0, 0.0}, 1.0, sigma, epsilon, 0, 0);

    container.addParticle(p1);
    container.addParticle(p2);

    container.updateContainer(BoundaryCondition::Periodic, BoundaryCondition::Periodic,
        BoundaryCondition::Periodic, BoundaryCondition::Periodic,
        BoundaryCondition::Outflow, BoundaryCondition::Outflow);

    // Reset forces
    container.forEachParticle([](Particle& p) {
        p.getF() = {0.0, 0.0, 0.0};
    });

    forceCalculator.computeForces(container);

    // Check if force was applied
    bool force_not_applied = true;
    container.forEachParticle([&](Particle& p) {
        auto f = p.getF();
        if (std::abs(f[0]) > 1e-6 || std::abs(f[1]) > 1e-6) {
            force_not_applied = false;
        }
    });

    EXPECT_FALSE(force_not_applied);
}
TEST(LinkedCellContainerTest, ExcludesPairsBeyondCutoffInSameAndAdjacentCells) {
    // Same cell but diagonal distance > rc; adjacent cells but distance > rc.
    const std::array<std::array<double, 3>, 2> farPositions{{{2.8, 2.8, 2.8}, {5.8, 0.1, 0.1}}};
    for (const int strategy : {0, 1, 2}) {
        for (const auto& far : farPositions) {
            LinkedCellContainer container({9.0, 9.0, 9.0}, 3.0, strategy);
            container.emplaceParticle({0.1, 0.1, 0.1}, {0., 0., 0.}, 1., 0, 1., 1., 0);
            container.emplaceParticle(far, {0., 0., 0.}, 1., 0, 1., 1., 0);
            LennardJonesForceCalculator calc;
            calc.computeForces(container);
            container.forEachParticle([](Particle& p) {
                for (double force : p.getF()) EXPECT_DOUBLE_EQ(force, 0.0);
            });
        }
    }
}

TEST(LinkedCellContainerTest, StrategiesMatchDirectSumForNearbyParticles) {
    const std::array<std::array<double, 3>, 3> positions{{{2.5, 2.5, 2.5}, {3.8, 2.5, 2.5}, {2.5, 3.8, 2.5}}};
    DirectSumContainer reference;
    for (const auto& position : positions) reference.emplaceParticle(position, {0., 0., 0.}, 1., 0, 1., 1., 0);
    LennardJonesForceCalculator calc;
    calc.computeForces(reference);
    for (const int strategy : {0, 1, 2}) {
        LinkedCellContainer container({9.0, 9.0, 9.0}, 3.0, strategy);
        for (const auto& position : positions) container.emplaceParticle(position, {0., 0., 0.}, 1., 0, 1., 1., 0);
        calc.computeForces(container);
        container.forEachParticle([&](Particle& p) {
            for (const auto& expected : reference.getParticles()) {
                if (p.getX() != expected.getX()) continue;
                for (int d = 0; d < 3; ++d) EXPECT_NEAR(p.getF()[d], expected.getF()[d], 1e-12);
            }
        });
    }
}

TEST(LinkedCellContainerTest, WrapsRealParticlesAcrossPeriodicFaces) {
    LinkedCellContainer container({10.0, 10.0, 10.0}, 2.0, 0);
    auto& p = container.emplaceParticle({9.9, 0.1, 5.0}, {1., -1., 0.}, 1., 0, 1., 1., 0);
    p.getX() = {10.2, -0.3, 5.0};
    container.updateContainer(BoundaryCondition::Periodic, BoundaryCondition::Periodic,
                              BoundaryCondition::Periodic, BoundaryCondition::Periodic,
                              BoundaryCondition::Outflow, BoundaryCondition::Outflow);
    EXPECT_EQ(container.getParticleNum(), 1u);
    container.forEachParticle([](Particle& real) {
        EXPECT_NEAR(real.getX()[0], 0.2, 1e-12);
        EXPECT_NEAR(real.getX()[1], 9.7, 1e-12);
        EXPECT_DOUBLE_EQ(real.getX()[2], 5.0);
    }, true);
}

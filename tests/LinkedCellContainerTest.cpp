#include "gtest/gtest.h"
#include "LinkedCellContainer.h"
// tests if particles outside a not reflective domain are removed
TEST(LinkedCellContainerTest, RemovesParticlesOutsideDomain) {
    LinkedCellContainer container({10.0, 10.0, 0.0}, 1.0);

    container.emplaceParticle({10.9, 5.0, 0.0}, {0., 0., 0.}, 1., 5, 1, 0, 0);  // Outside right
    container.emplaceParticle({-0.9, 5.0, 0.0}, {0., 0., 0.}, 1., 5, 1, 0, 0);  // Outside left
    container.emplaceParticle({5.0, 5.0, 0.0}, {0., 0., 0.}, 1., 5, 1, 0, 0);   // Inside

    container.updateContainer(false, false, false, false);  // all outflow

    EXPECT_EQ(container.getParticleNum(), 1);  // Only one remains
}
//tests if ghost particles are created for particles near the X boarder
TEST(LinkedCellContainerTest, CreatesGhostParticlesXBoundaries) {
    LinkedCellContainer container({10.0, 10.0, 0.0}, 1.0);

    container.emplaceParticle({0.5, 5.0, 0.0}, {0., 0., 0.}, 1., 0, 5, 1, 0);   // Near left wall
    container.emplaceParticle({9.5, 5.0, 0.0}, {0., 0., 0.}, 1., 5, 1, 0, 0);   // Near right wall
    container.emplaceParticle({3.0, 5.0, 0.0}, {0., 0., 0.}, 1., 5, 1, 0, 0);   // Not near wall

    container.updateContainer(true, true, false, false);

    EXPECT_GE(container.getParticleNum(), 5);  // 2 real + 2 ghost + 1 real
}
//tests if ghost particles are created for particles near the Y boarder
TEST(LinkedCellContainerTest, CreatesGhostParticlesYBoundaries) {
    LinkedCellContainer container({10.0, 10.0, 0.0}, 1.0);

    container.emplaceParticle({5.0, 0.5, 0.0}, {0., 0., 0.}, 1., 5, 1, 0, 0);   // Near bottom wall
    container.emplaceParticle({5.0, 9.5, 0.0}, {0., 0., 0.}, 1., 5, 1, 0, 0);   // Near top wall
    container.emplaceParticle({3.0, 5.0, 0.0}, {0., 0., 0.}, 1., 5, 1, 0, 0);   // Not near a wall

    container.updateContainer(false, false, true, true);

    EXPECT_GE(container.getParticleNum(), 5);  // 2 real + 2 ghost + 1 real
}
// tests if ghost particles are (not) created/ removed with mixed boundary conditions
TEST(LinkedCellContainerTest, MixedBoundaryConditions) {
    LinkedCellContainer container({10.0, 10.0, 0.0}, 1.0);

    container.emplaceParticle({0.5, 0.5, 0.0}, {0., 0., 0.}, 1., 5, 1, 0, 0);  // Lower-left corner
    container.emplaceParticle({10.9, 9.5, 0.0}, {0., 0., 0.}, 1., 5, 1, 0, 0); // outside of side not reflective

    container.updateContainer(true, false, false, true);  // left & top reflective

    EXPECT_GE(container.getParticleNum(), 2);  // original + 1 ghost - outside particle

}
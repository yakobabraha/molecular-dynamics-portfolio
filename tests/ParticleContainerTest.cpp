#include "DirectSumContainer.h"
#include "gtest/gtest.h"
#include "../src/ParticleContainer.h"

// Check that forEachParticlePair applies function for all pairs one time
TEST(DirectSumContainerTest, ForEachParticlePair) {
    DirectSumContainer container;
    const Particle p1({}, {}, 0, 5, 0.5, 0);
    const Particle p2({}, {}, 1, 5, 0.5, 0);
    const Particle p3({}, {}, 2, 5, 0.5, 0);
    const Particle p4({}, {}, 3, 5, 0.5, 0);
    container.addParticle(p1);
    container.addParticle(p2);
    container.addParticle(p3);
    container.addParticle(p4);


    container.forEachParticlePair([](Particle& p1, Particle& p2)
    {
        p1.getX()[0] += 1;
        p2.getX()[0] += 1;
        return std::array<double, 3>{};
    });
    for (auto it = container.getParticles().begin(); it != container.getParticles().end(); ++it)
    {
        EXPECT_DOUBLE_EQ(it->getX()[0], 3.0);
    }
}

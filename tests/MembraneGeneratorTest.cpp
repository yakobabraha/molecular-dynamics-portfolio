#include <gtest/gtest.h>
#include <algorithm>
#include <map>

#include "MembraneGenerator.h"
#include "DirectSumContainer.h"
#include "Particle.h"

// Helper to build a grid map from (i,j) -> Particle*
static std::map<std::pair<int,int>, Particle*> buildGridMap(ParticleContainer& container) {
    std::map<std::pair<int,int>, Particle*> grid;
    container.forEachParticle([&](Particle& p) {
        auto pos = p.getMembraneGridPosition();
        grid[pos] = &p;
    });
    return grid;
}

static void expectSymmetricBonds(const std::map<std::pair<int, int>, Particle*>& grid,
                                 const Particle& particle) {
    for (Particle::MembraneId neighbor_id : particle.getNeighborIds()) {
        const auto neighbor = std::find_if(grid.begin(), grid.end(), [neighbor_id](const auto& entry) {
            return entry.second->getMembraneId() == neighbor_id;
        });
        ASSERT_NE(neighbor, grid.end());
        const auto& bonds = neighbor->second->getNeighborIds();
        EXPECT_NE(std::find(bonds.begin(), bonds.end(), particle.getMembraneId()), bonds.end());
    }
}

// Test 2x2 membrane: all four are corners and should have 3 neighbors each.
TEST(MembraneGeneratorTest, TwoByTwoNeighborCounts) {
    DirectSumContainer container;
    // origin = (0,0,0), width=2, height=2, spacing=1.0, mass=1, sigma=1, epsilon=1, type=0
    MembraneGenerator::generateMembrane(container, {0,0,0}, 2, 2, 1.0, 1.0, 1.0, 1.0, 0);

    auto grid = buildGridMap(container);
    ASSERT_EQ(grid.size(), 4u);

    for (auto& entry : grid) {
        Particle* p = entry.second;
        // Each of the 4 corner particles in a 2x2 grid has exactly 3 neighbors.
        EXPECT_EQ(p->getNeighborIds().size(), 3u) << "Particle at (" << entry.first.first
                                                << "," << entry.first.second
                                                << ") should have 3 neighbors.";
        expectSymmetricBonds(grid, *p);
    }
}

// Test 3x3 membrane: corners=3 neighbors, edges=5, center=8
TEST(MembraneGeneratorTest, ThreeByThreeNeighborCounts) {
    DirectSumContainer container;
    MembraneGenerator::generateMembrane(container, {0,0,0}, 3, 3, 1.0, 1.0, 1.0, 1.0, 0);

    auto grid = buildGridMap(container);
    ASSERT_EQ(grid.size(), 9u);

    for (auto& entry : grid) {
        int i = entry.first.first;
        int j = entry.first.second;
        Particle* p = entry.second;

        size_t expected = 0;
        bool isCorner = ( (i==0||i==2) && (j==0||j==2) );
        bool isEdge   = ( (i==0||i==2) ^ (j==0||j==2) ); // xor: one coordinate at boundary only
        if (isCorner)      expected = 3;
        else if (isEdge)   expected = 5;
        else               expected = 8;

        EXPECT_EQ(p->getNeighborIds().size(), expected)
                            << "Particle at (" << i << "," << j << ") has wrong neighbor count.";

        expectSymmetricBonds(grid, *p);
    }
}

// Test that grid positions are recorded correctly
TEST(MembraneGeneratorTest, GridPositionAssignment) {
    DirectSumContainer container;
    const int W = 4, H = 5;
    MembraneGenerator::generateMembrane(container, {0,0,0}, W, H, 2.0, 1.0, 1.0, 1.0, 0);

    auto grid = buildGridMap(container);
    ASSERT_EQ(grid.size(), static_cast<size_t>(W*H));

    // Verify that every (i,j) in the expected range appears exactly once
    for (int i = 0; i < W; ++i) {
        for (int j = 0; j < H; ++j) {
            auto it = grid.find({i,j});
            ASSERT_NE(it, grid.end()) << "Missing particle at grid position (" << i << "," << j << ")";
        }
    }
}

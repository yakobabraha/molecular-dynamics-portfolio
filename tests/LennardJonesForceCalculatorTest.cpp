/**
 * @file tests/LennardJonesForceCalculatorTest.cpp
 * @brief Unit tests for LennardJonesForceCalculator using Google Test.
 */

#include "gtest/gtest.h"
#include "LennardJonesForceCalculator.h"
#include "ParticleContainer.h"
#include "DirectSumContainer.h"
#include "LinkedCellContainer.h"
#include <cmath>

constexpr double epsilon_tol = 1e-7;  // relaxed tolerance for floating‐point noise

//----------------------------------------------------------------------------|
// Homogeneous σ=ε=1.0 tests
//----------------------------------------------------------------------------|

TEST(LennardJonesForceTest, SymmetricForceBetweenTwoParticles) {
    DirectSumContainer container;
    const double r_min = std::pow(2.0, 1.0/6.0);

    std::array<double,3> x1{0.0,0.0,0.0}, x2{r_min,0.0,0.0}, v{0.0,0.0,0.0};
    container.emplaceParticle(x1, v, 1.0, 1, 1, 0, 0);
    container.emplaceParticle(x2, v, 1.0, 1, 1, 0, 0);

    LennardJonesForceCalculator calc;
    calc.computeForces(container);

    const auto& p = container.getParticles();
    const auto& f1 = p[0].getF();
    const auto& f2 = p[1].getF();

    // Newton's 3rd law
    for (int d = 0; d < 3; ++d) {
        EXPECT_NEAR(f1[d], -f2[d], epsilon_tol);
    }

    // Near-zero at equilibrium
    double mag = std::sqrt(f1[0]*f1[0] + f1[1]*f1[1] + f1[2]*f1[2]);
    EXPECT_LT(mag, epsilon_tol);
}

/**
 * @test FarApartParticlesExperienceNoForce
 * @brief Ensures that particles very far apart exert negligible force on each other.
 */
TEST(LennardJonesForceTest, FarApartParticlesExperienceNoForce) {
    DirectSumContainer c;
    c.emplaceParticle({0.0,0.0,0.0}, {0.0,0.0,0.0}, 1.0, 1, 1, 0, 0);
    c.emplaceParticle({100.0,0.0,0.0}, {0.0,0.0,0.0}, 1.0, 1, 1, 0, 0);

    LennardJonesForceCalculator calc;
    calc.computeForces(c);

    for (auto& p : c.getParticles()) {
        for (double F : p.getF()) {
            EXPECT_NEAR(F, 0.0, 1e-8);
        }
    }
}

/**
 * @test ForceDistributionIn3x3Grid
 * @brief Tests that particles in a regular 3x3 grid have finite, symmetric force contributions.
 *
 * Particles are spaced at approximately the Lennard-Jones equilibrium distance.
 * This ensures that interaction exists but is not extreme (no overlap).
 */
TEST(LennardJonesForceGridTest, ForceDistributionIn3x3Grid) {
    DirectSumContainer c;
    const double spacing = 1.1225;
    std::array<double,3> v{0.0,0.0,0.0};
    for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j) {
            c.emplaceParticle({i*spacing, j*spacing, 0.0}, v, 1.0, 1, 1, 0, 0);
        }
    }

    LennardJonesForceCalculator calc;
    calc.computeForces(c);

    for (auto& p : c.getParticles()) {
        double mag = std::sqrt(
                p.getF()[0]*p.getF()[0] +
                p.getF()[1]*p.getF()[1] +
                p.getF()[2]*p.getF()[2]
        );
        EXPECT_TRUE(std::isfinite(mag));
        EXPECT_LT(mag, 10.0);
    }
}

//Tests that no forces are applied if too far away from ghost particle
TEST(LennardJonesForceCalculatorTest, GhostParticleDoesNotApplyForceIfTooFar) {
    LinkedCellContainer c({10.0, 10.0, 1.0}, 1.0, 0);
    c.emplaceParticle({0.9, 5.0, 0.0}, {0.0,0.0,0.0}, 1.0, 1, 1, 0, 0);
    c.updateContainer(BoundaryCondition::Reflecting, BoundaryCondition::Outflow, BoundaryCondition::Outflow,
                    BoundaryCondition::Outflow, BoundaryCondition::Outflow, BoundaryCondition::Outflow);
    c.forEachParticle([](Particle& p){ p.getF() = {0.0,0.0,0.0}; });

    LennardJonesForceCalculator calc;
    calc.computeForces(c);

    bool force = false;
    c.forEachParticle([&](Particle& p){
        if (p.getType() == 0) {
            double m = std::hypot(p.getF()[0], p.getF()[1]);
            if (m > 1e-6) force = true;
        }
    });
    EXPECT_FALSE(force);
}

//----------------------------------------------------------------------------|
// Heterogeneous mixing σ₁≠σ₂ tests (ε uses same per-particle value)
//----------------------------------------------------------------------------|

TEST(LennardJonesMixingTest, ZeroForceAtMixedEquilibriumDistance) {
    DirectSumContainer c;

    // per-particle σ (and ε) passed as mass
    double sigma1 = 1.0, sigma2 = 1.5;

    // mixed σ and equilibrium distance
    double sigma_ij = 0.5 * (sigma1 + sigma2);
    double r_min    = std::pow(2.0, 1.0/6.0) * sigma_ij;

    std::array<double,3> x1{0.0,0.0,0.0}, x2{r_min,0.0,0.0}, v{0.0,0.0,0.0};
    c.emplaceParticle(x1, v, sigma1, 0, 0, 0, 0);
    c.emplaceParticle(x2, v, sigma2, 0, 0, 0, 0);

    // global parameters are unused by mixing rule
    LennardJonesForceCalculator calc;
    calc.computeForces(c);

    const auto& p = c.getParticles();
    const auto& f1 = p[0].getF();
    const auto& f2 = p[1].getF();

    for (int d = 0; d < 3; ++d) {
        EXPECT_NEAR(f1[d], -f2[d], epsilon_tol);
        EXPECT_NEAR(f1[d],  0.0,    epsilon_tol);
    }
}

// handy epsilon for floating‐point comparisons
static constexpr double tol = 1e-12;

TEST(SmoothingKernel, AtOrBelowRl_IsOne) {
    double rl = 1.5, rc = 3.0;
    // r² exactly rl²
    EXPECT_DOUBLE_EQ(Smoothing(rl*rl, rl, rc), 1.0);
    // r² well below rl²
    EXPECT_DOUBLE_EQ(Smoothing(0.5*rl*rl, rl, rc), 1.0);
}

TEST(SmoothingKernel, AtOrAboveRc_IsZero) {
    double rl = 1.0, rc = 2.5;
    // r² exactly rc²
    EXPECT_DOUBLE_EQ(Smoothing(rc*rc, rl, rc), 0.0);
    // r² well above rc²
    EXPECT_DOUBLE_EQ(Smoothing(10.0, rl, rc), 0.0);
}

TEST(SmoothingKernel, BetweenRlAndRc_IsStrictlyBetweenZeroAndOne) {
    double rl = 1.0, rc = 3.0;
    double r = 2.0;
    double s = Smoothing(r*r, rl, rc);
    EXPECT_GT(s, 0.0);
    EXPECT_LT(s, 1.0);
}

TEST(SmoothingKernel, DerivativeAtBoundaries_IsZero) {
    double rl = 1.2, rc = 2.8;
    // At r = rl, dS/dr == 0
    EXPECT_DOUBLE_EQ(dSdr(rl, rl*rl, rl, rc), 0.0);
    // At r = rc, dS/dr == 0
    EXPECT_DOUBLE_EQ(dSdr(rc, rc*rc, rl, rc), 0.0);
}

TEST(ForceMag, ZeroBeyondCutoff) {
    double eps   = 1.0;
    double sigma = 1.0;
    double rl    = 1.0;
    double rc    = 2.0;
    double r     = 2.0;        // exactly at cutoff ⇒ F = 0
    double r2    = r*r;
    double F = SmoothedLJForceMag(r, r2, eps, sigma, rl, rc);
    EXPECT_DOUBLE_EQ(F, 0.0);
}

TEST(ForceMag, MatchesPlainLJWhenBelowRl) {
    double eps   = 0.8;
    double sigma = 1.2;
    double rl    = 2.0;
    double rc    = 4.0;
    double r     = 1.5;         // r < rl ⇒ smoothing=1, dS/dr=0
    double r2    = r*r;

    // compute the code‐under‐test value
    double Fsm = SmoothedLJForceMag(r, r2, eps, sigma, rl, rc);

    // plain LJ: dU/dr = -24 ε [ 2(σ/r)^12 − (σ/r)^6 ] / r
    double inv_r2   = (sigma*sigma) / r2;
    double inv_r6   = inv_r2*inv_r2*inv_r2;
    double inv_r12  = inv_r6*inv_r6;
    double dUdr     = 24.0*eps*(inv_r6 - 2.0*inv_r12) / r;
    double Fplain   = -dUdr;

    EXPECT_NEAR(Fsm, Fplain, tol);
}

TEST(ForceMag, SmoothsForceMagnitudeBetweenRlAndRc) {
    double eps   = 1.0;
    double sigma = 1.0;
    double rl    = 1.0;
    double rc    = 3.0;
    double r     = 2.0;         // between rl and rc
    double r2    = r*r;

    double Fsm    = SmoothedLJForceMag(r, r2, eps, sigma, rl, rc);

    // plain LJ at same r
    double inv_r2  = 1.0/r2;
    double inv_r6  = inv_r2*inv_r2*inv_r2;
    double inv_r12 = inv_r6*inv_r6;
    double dUdr    = 24.0*eps*(inv_r6 - 2.0*inv_r12)/r;
    double Fplain  = -dUdr;

    // with smoothing, |Fsm| must be strictly smaller than |Fplain|
    EXPECT_LT(std::fabs(Fsm), std::fabs(Fplain));
}

TEST(ForceMag, MatchesNegativeNumericalDerivativeOfPotential) {
    constexpr double eps = 1.0, sigma = 1.0, rl = 1.5, rc = 3.0;
    const auto potential = [&](double r) {
        const double ratio6 = std::pow(sigma / r, 6);
        return 4.0 * eps * (ratio6 * ratio6 - ratio6) * Smoothing(r*r, rl, rc);
    };
    constexpr double h = 1e-6;
    for (double r : {1.0, 1.3, 1.8, 2.5}) {
        const double expected = -(potential(r + h) - potential(r - h)) / (2.0*h);
        EXPECT_NEAR(SmoothedLJForceMag(r, r*r, eps, sigma, rl, rc), expected, 1e-6);
    }
}

TEST(LennardJonesForceTest, CoincidentParticlesDoNotProduceNaN) {
    DirectSumContainer container;
    for (int i = 0; i < 2; ++i) {
        container.emplaceParticle({1.0, 1.0, 1.0}, {0.0, 0.0, 0.0}, 1.0, 0, 1.0, 1.0, 0);
    }
    LennardJonesForceCalculator calc;
    calc.computeForces(container);
    calc.computeRepulsiveForces(container);
    for (const auto& particle : container.getParticles()) {
        for (double force : particle.getF()) EXPECT_DOUBLE_EQ(force, 0.0);
    }
}

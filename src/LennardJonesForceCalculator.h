//
// Created by niko on 22.05.2025.
//

#ifndef PSEMOLDYN_GROUPA_LENNARDJONESFORCECALCULATOR_H
#define PSEMOLDYN_GROUPA_LENNARDJONESFORCECALCULATOR_H
#pragma once

#include "ForceCalculator.h"
#include "ParticleContainer.h"

class LennardJonesForceCalculator : public ForceCalculator {
public:
    void computeForces(ParticleContainer& container) override;

private:
    static constexpr double epsilon = 1.0;  // ε
    static constexpr double sigma = 1.0;    // σ
};

#endif //PSEMOLDYN_GROUPA_LENNARDJONESFORCECALCULATOR_H

// ForceCalculator.h
#ifndef FORCECALCULATOR_H
#define FORCECALCULATOR_H

#include "ParticleContainer.h"

class ForceCalculator {
public:
    virtual void computeForces(ParticleContainer& container) = 0;
    virtual ~ForceCalculator() = default;
};

#endif // FORCECALCULATOR_H

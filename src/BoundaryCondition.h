//
// Created by yakob on 24.06.2025.
//

#pragma once
#include <stdexcept>

enum class BoundaryCondition {
    Reflecting,
    Outflow,
    Periodic
};
/*
 * @brief turns string to BoundaryCondition enum (reflecting, outflow, periodic)
 */
inline BoundaryCondition stringToBoundaryCondition(const std::string& s) {
    if (s == "reflecting") {
        return BoundaryCondition::Reflecting;
    } else if (s == "outflow") {
        return BoundaryCondition::Outflow;
    } else if (s == "periodic") {
        return BoundaryCondition::Periodic;
    } else {
        throw std::invalid_argument("Unknown boundary type: " + s);
    }
}

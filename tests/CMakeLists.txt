enable_testing()

add_executable(ParticleContainerTest
        ParticleContainerTest.cpp
        LennardJonesForceCalculatorTest.cpp
        ParticleGeneratorTest.cpp
        LinkedCellContainerTest.cpp
        ThermostatTest.cpp

        ${CMAKE_SOURCE_DIR}/src/Particle.cpp
        ${CMAKE_SOURCE_DIR}/src/DirectSumContainer.cpp
        ${CMAKE_SOURCE_DIR}/src/LennardJonesForceCalculator.cpp
        ${CMAKE_SOURCE_DIR}/src/LinkedCellContainer.cpp
        ${CMAKE_SOURCE_DIR}/src/CuboidGenerator.cpp
        ${CMAKE_SOURCE_DIR}/src/Thermostat.cpp
        GravityTest.cpp
        MembraneGeneratorTest.cpp
        ${CMAKE_SOURCE_DIR}/src/MembraneGenerator.cpp)
target_link_libraries(ParticleContainerTest gtest_main spdlog)

target_include_directories(ParticleContainerTest
        PRIVATE
        ${CMAKE_SOURCE_DIR}/src
        ${CMAKE_SOURCE_DIR}/libs/libxsd          # für MolSimConfig.hxx
        ${CMAKE_SOURCE_DIR}/libs/libxsd/xsd      # XSD-Runtime-Headers
        )
include(GoogleTest)
gtest_discover_tests(ParticleContainerTest)
enable_testing()

add_executable(ParticleContainerTest
        # your test sources
        ParticleContainerTest.cpp
        LennardJonesForceCalculatorTest.cpp
        ParticleGeneratorTest.cpp
        LinkedCellContainerTest.cpp
        ThermostatTest.cpp
        GravityTest.cpp
        MembraneGeneratorTest.cpp
        HarmonicForceCalculatorTest.cpp
        ThermoStatsCalculatorTest.cpp


        ${CMAKE_SOURCE_DIR}/src/Particle.cpp
        ${CMAKE_SOURCE_DIR}/src/DirectSumContainer.cpp
        ${CMAKE_SOURCE_DIR}/src/LennardJonesForceCalculator.cpp
        ${CMAKE_SOURCE_DIR}/src/ThermoStatsCalculator.cpp
        ${CMAKE_SOURCE_DIR}/src/LinkedCellContainer.cpp
        ${CMAKE_SOURCE_DIR}/src/CuboidGenerator.cpp
        ${CMAKE_SOURCE_DIR}/src/Thermostat.cpp
        ${CMAKE_SOURCE_DIR}/src/MembraneGenerator.cpp
        ${CMAKE_SOURCE_DIR}/src/HarmonicForceCalculator.cpp
        )

target_link_libraries(ParticleContainerTest
        PRIVATE
        gtest_main
        spdlog::spdlog
        )

target_include_directories(ParticleContainerTest
        PRIVATE
        ${CMAKE_SOURCE_DIR}/src
        ${CMAKE_SOURCE_DIR}/libs/libxsd
        ${CMAKE_SOURCE_DIR}/libs/libxsd/xsd
        )

include(GoogleTest)
gtest_discover_tests(ParticleContainerTest)

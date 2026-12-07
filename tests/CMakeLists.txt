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

add_test(NAME MolSim.CliConfiguration
    COMMAND "${CMAKE_COMMAND}"
        "-DPROGRAM=$<TARGET_FILE:MolSim>"
        "-DSCHEMA=${PROJECT_SOURCE_DIR}/src/MolSimConfig.xsd"
        "-DCASE_ROOT=${CMAKE_CURRENT_BINARY_DIR}/simulation-cli"
        -P "${CMAKE_CURRENT_SOURCE_DIR}/SimulationCliTest.cmake")

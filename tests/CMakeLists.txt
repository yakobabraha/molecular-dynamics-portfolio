enable_testing()

add_executable(ParticleContainerTest
        ParticleContainerTest.cpp
        LennardJonesForceCalculatorTest.cpp
        CuboidFileReaderTest.cpp
        ParticleGeneratorTest.cpp
        LinkedCellContainerTest.cpp

        ${CMAKE_SOURCE_DIR}/src/Particle.cpp
        ${CMAKE_SOURCE_DIR}/src/DirectSumContainer.cpp
        ${CMAKE_SOURCE_DIR}/src/LennardJonesForceCalculator.cpp
        ${CMAKE_SOURCE_DIR}/src/CuboidFileReader.cpp
        ${CMAKE_SOURCE_DIR}/src/ParticleGenerator.cpp
        ${CMAKE_SOURCE_DIR}/src/LinkedCellContainer.cpp
)
target_link_libraries(ParticleContainerTest gtest_main spdlog)

target_include_directories(ParticleContainerTest PRIVATE ${CMAKE_SOURCE_DIR}/src)

include(GoogleTest)
gtest_discover_tests(ParticleContainerTest)
enable_testing()

add_executable(ParticleContainerTest ParticleContainerTest.cpp
        ${CMAKE_SOURCE_DIR}/src/Particle.cpp
        ${CMAKE_SOURCE_DIR}/src/ParticleContainer.cpp LennardJonesForceCalculatorTest.cpp CuboidFileReaderTest.cpp CuboidFileReaderTest.cpp CuboidGeneratorTest.cpp CuboidGeneratorTest.cpp)
target_link_libraries(ParticleContainerTest gtest_main)

target_include_directories(ParticleContainerTest PRIVATE ${CMAKE_SOURCE_DIR}/src)

include(GoogleTest)
gtest_discover_tests(ParticleContainerTest)
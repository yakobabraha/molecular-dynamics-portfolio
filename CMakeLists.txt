cmake_minimum_required(VERSION 3.10)

# define project name, version
project(PSEMolDyn_GroupA VERSION 0.0.1)

option(LOG_LEVEL "Set log level (trace, debug, info, warn, error, critical, off)" "info")
add_compile_definitions(LOG_LEVEL="${LOG_LEVEL}")

# Set SPDLOG_ACTIVE_LEVEL based on LOG_LEVEL
if(LOG_LEVEL STREQUAL "trace")
    add_compile_definitions(SPDLOG_ACTIVE_LEVEL=SPDLOG_LEVEL_TRACE)
elseif(LOG_LEVEL STREQUAL "debug")
    add_compile_definitions(SPDLOG_ACTIVE_LEVEL=SPDLOG_LEVEL_DEBUG)
elseif(LOG_LEVEL STREQUAL "info")
    add_compile_definitions(SPDLOG_ACTIVE_LEVEL=SPDLOG_LEVEL_INFO)
elseif(LOG_LEVEL STREQUAL "warn")
    add_compile_definitions(SPDLOG_ACTIVE_LEVEL=SPDLOG_LEVEL_WARN)
elseif(LOG_LEVEL STREQUAL "error")
    add_compile_definitions(SPDLOG_ACTIVE_LEVEL=SPDLOG_LEVEL_ERROR)
elseif(LOG_LEVEL STREQUAL "critical")
    add_compile_definitions(SPDLOG_ACTIVE_LEVEL=SPDLOG_LEVEL_CRITICAL)
elseif(LOG_LEVEL STREQUAL "off")
    add_compile_definitions(SPDLOG_ACTIVE_LEVEL=SPDLOG_LEVEL_OFF)
endif()

# let ccmake and cmake-gui offer the default build type options
set_property(CACHE CMAKE_BUILD_TYPE PROPERTY STRINGS "Debug;Release;RelWithDebInfo;MinSizeRel")

# set Release as the default build type if it is not yet set.
if(NOT CMAKE_BUILD_TYPE)
    set(CMAKE_BUILD_TYPE "Release" CACHE STRING
            "Choose the type of build, options are: Debug Release RelWithDebInfo MinSizeRel." FORCE)
endif(NOT CMAKE_BUILD_TYPE)

# collect all cpp files
file(GLOB_RECURSE MY_SRC
    "${CMAKE_CURRENT_SOURCE_DIR}/src/*.cpp"
    # header don't need to be included but this might be necessary for some IDEs
    "${CMAKE_CURRENT_SOURCE_DIR}/src/*.h"
)

# create make target
add_executable(MolSim ${MY_SRC} src/ParticleContainer.h src/ForceCalculator.h src/GravitationalForceCalculator.h src/OutputWriter.h src/VTKOutputWriter.h src/CuboidFileReader.h src/CuboidFileReader.cpp src/CuboidGenerator.h src/CuboidGenerator.cpp src/LennardJonesForceCalculator.h src/LennardJonesForceCalculator.h src/LennardJonesForceCalculator.cpp src/LennardJonesForceCalculator.cpp src/SimulationConfigReader.hpp src/SimulationConfigReader.cpp src/CuboidXsdReader.hpp src/CuboidXsdReader.cpp src/DiscGenerator.hpp src/DiscGenerator.hpp src/DiscGenerator.cpp src/DiscGenerator.cpp)

# set cxx standard. You may raise this if you want.
target_compile_features(MolSim
        PRIVATE
            cxx_std_17
)

target_include_directories(MolSim
        PUBLIC
            ${CMAKE_CURRENT_SOURCE_DIR}/libs/libxsd
        PRIVATE
            ${CMAKE_CURRENT_SOURCE_DIR}/src
)

target_link_libraries(MolSim
        # stuff that is used in headers and source files
        PUBLIC
            xerces-c
            spdlog::spdlog
)

# activate all compiler warnings. Clean up your code :P
# depending on the compiler different flags are used
target_compile_options(MolSim
        PRIVATE
            $<$<CXX_COMPILER_ID:GNU>:-Wall>
            # disable some spam warnings for icpc...
            $<$<CXX_COMPILER_ID:Intel>:-w3 -wd383,981,1418,1572,2259>
)

list(APPEND CMAKE_MODULE_PATH ${PROJECT_SOURCE_DIR}/cmake/modules)

set(DOXYGEN_EXECUTABLE "/usr/bin/doxygen")
include(doxygen)

enable_testing()

include(FetchContent)

FetchContent_Declare(
        googletest
        URL https://github.com/google/googletest/archive/refs/tags/v1.17.0.zip
)
# download only for the first time
FetchContent_MakeAvailable(googletest)

add_subdirectory(tests)

FetchContent_Declare(
        spdlog
        GIT_REPOSITORY https://github.com/gabime/spdlog.git
        GIT_TAG v1.15.3
)
FetchContent_MakeAvailable(spdlog)
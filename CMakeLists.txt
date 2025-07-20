cmake_minimum_required(VERSION 3.10)

# ─────────────────────────────────────  Projekt-Metadaten
project(PSEMolDyn_GroupA VERSION 0.0.1 LANGUAGES CXX)

# ─────────────────────────────────────  Logging-Level aus CMake-Cache
set(LOG_LEVEL_LIST TRACE DEBUG INFO WARN ERROR CRITICAL OFF)
set(LOG_LEVEL INFO CACHE STRING "spdlog logging level")
set_property(CACHE LOG_LEVEL PROPERTY STRINGS ${LOG_LEVEL_LIST})
list(FIND LOG_LEVEL_LIST ${LOG_LEVEL} LOG_LEVEL_INDEX)
if(LOG_LEVEL_INDEX EQUAL -1)
    message(FATAL_ERROR "Invalid logging level: ${LOG_LEVEL}")
endif()
add_compile_definitions(SPDLOG_ACTIVE_LEVEL=${LOG_LEVEL_INDEX})

# ─────────────────────────────────────  Standard-Einstellungen
set_property(CACHE CMAKE_BUILD_TYPE PROPERTY STRINGS "Debug;Release;RelWithDebInfo;MinSizeRel")
if(NOT CMAKE_BUILD_TYPE)
    set(CMAKE_BUILD_TYPE Release CACHE STRING "" FORCE)
endif()

# ─────────────────────────────────────  XSD-Runtime (zur Header-Version des xsd-Compilers)
set(XSD_RUNTIME_DIR ${CMAKE_CURRENT_SOURCE_DIR}/libs/libxsd/usr/local/include)   # ← hier liegt xsd/*
if(NOT EXISTS ${XSD_RUNTIME_DIR}/xsd)
    message(FATAL_ERROR "XSD runtime headers not found in ${XSD_RUNTIME_DIR}.")
endif()

# ─────────────────────────────────────  Quell­dateien
file(GLOB_RECURSE SRC_ALL CONFIGURE_DEPENDS
        ${CMAKE_CURRENT_SOURCE_DIR}/src/*.cpp
        )

# main() soll *nicht* in der Objekt-Bibliothek landen:
list(FILTER SRC_ALL EXCLUDE REGEX ".*/main\\.cpp$|.*/MolSim\\.cpp$")

# ─────────────────────────────────────  Kernbibliothek (einmal übersetzen)
add_library(molsim_core STATIC ${SRC_ALL}
        src/HarmonicForceCalculator.h
        src/HarmonicForceCalculator.cpp src/ThermoStatsCalculator.h src/ThermoStatsCalculator.cpp)
target_compile_features(molsim_core PUBLIC cxx_std_17)

target_include_directories(molsim_core
        PUBLIC
        ${CMAKE_CURRENT_SOURCE_DIR}/src
        ${XSD_RUNTIME_DIR}                    # xsd/… Runtime-Header
        )

target_link_libraries(molsim_core
        PUBLIC
        xerces-c
        spdlog::spdlog
        )

target_compile_options(molsim_core PRIVATE
        $<$<CXX_COMPILER_ID:GNU>:-Wall>
        $<$<CXX_COMPILER_ID:Intel>:-w3 -wd383,981,1418,1572,2259>
        )

# ─────────────────────────────────────  Executable
add_executable(MolSim src/MolSim.cpp src/MolSimConfig.cxx src/outputWriter/vtk-unstructured.cpp
        src/GravitationalForceCalculator.h src/MembraneGenerator.cpp src/ThermoStatsCalculator.h src/ThermoStatsCalculator.cpp)       # dein eigentliches main()
target_link_libraries(MolSim PRIVATE molsim_core)

# ─────────────────────────────────────  Abhängige Dritt­pakete (lokale cmake-Module)
list(APPEND CMAKE_MODULE_PATH ${PROJECT_SOURCE_DIR}/cmake/modules)
include(spdlog)           # installiert spdlog::spdlog
include(doxygen)
include(fetchGoogleTest)

enable_testing()
add_subdirectory(tests)

# ───────────────────────────────────── Profiling with gprof with RelWithDebInfo
if(CMAKE_BUILD_TYPE STREQUAL "RelWithDebInfo")
    message(STATUS "activating Profiling: Set -O3 and -pg for gprof")
    foreach(tgt molsim_core MolSim)
        target_compile_options(${tgt} PRIVATE -O3 -pg)
        target_link_options(${tgt} PRIVATE -pg)
    endforeach()
endif()

#───────────────────────────────────── OpenMP
find_package(OpenMP)

if(OpenMP_CXX_FOUND)
    message(STATUS "OpenMP found – enabling parallelization")
    target_link_libraries(MolSim PRIVATE OpenMP::OpenMP_CXX)
    target_link_libraries(molsim_core PRIVATE OpenMP::OpenMP_CXX)
endif()
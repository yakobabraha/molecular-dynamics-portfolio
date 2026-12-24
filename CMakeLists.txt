cmake_minimum_required(VERSION 3.16)
# ─────────────────────────────────────  Project-Metadata
project(PSEMolDyn_GroupA VERSION 0.0.1 LANGUAGES CXX)

# ─────────────────────────────────────  Logging-Level from CMake-Cache
set(LOG_LEVEL_LIST TRACE DEBUG INFO WARN ERROR CRITICAL OFF)
set(LOG_LEVEL INFO CACHE STRING "spdlog logging level")
set_property(CACHE LOG_LEVEL PROPERTY STRINGS ${LOG_LEVEL_LIST})
list(FIND LOG_LEVEL_LIST ${LOG_LEVEL} LOG_LEVEL_INDEX)
if(LOG_LEVEL_INDEX EQUAL -1)
    message(FATAL_ERROR "Invalid logging level: ${LOG_LEVEL}")
endif()
add_compile_definitions(SPDLOG_ACTIVE_LEVEL=${LOG_LEVEL_INDEX})

# ─────────────────────────────────────  Default settings
if(NOT CMAKE_CONFIGURATION_TYPES)
    if(NOT CMAKE_BUILD_TYPE)
        set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
    endif()
    set_property(CACHE CMAKE_BUILD_TYPE PROPERTY STRINGS Debug Release RelWithDebInfo MinSizeRel)
endif()

if(MSVC)
    add_compile_options(/utf-8)
    set(gtest_force_shared_crt ON CACHE BOOL "Use a shared MSVC runtime for GoogleTest")
endif()

# ─────────────────────────────────────  XSD-Runtime (for header-version of xsd-compiler)
set(XSD_RUNTIME_DIR ${CMAKE_CURRENT_SOURCE_DIR}/libs/libxsd/usr/local/include)   # ← xsd/*
if(NOT EXISTS ${XSD_RUNTIME_DIR}/xsd)
    message(FATAL_ERROR "XSD runtime headers not found in ${XSD_RUNTIME_DIR}.")
endif()

# ─────────────────────────────────────  Source­files
file(GLOB_RECURSE SRC_ALL CONFIGURE_DEPENDS
        ${CMAKE_CURRENT_SOURCE_DIR}/src/*.cpp
        )

# main() should *not* be in the object library:
list(FILTER SRC_ALL EXCLUDE REGEX ".*/main\\.cpp$|.*/MolSim\\.cpp$")

# ───────────────────────────────────── core library
add_library(molsim_core STATIC ${SRC_ALL} src/MolSimConfig.cxx)
target_compile_features(molsim_core PUBLIC cxx_std_17)
# The configuration parser and VTK writer share the same XSD runtime types.
target_compile_definitions(molsim_core PUBLIC XSD_CXX11)

target_include_directories(molsim_core
        PUBLIC
        ${CMAKE_CURRENT_SOURCE_DIR}/src
        ${XSD_RUNTIME_DIR}                    # xsd/… Runtime-Header
        )
find_package(XercesC)
if (XercesC_FOUND)
    message(STATUS "XercesC found through find_package.")
    set(XERCES_LIB XercesC::XercesC)
else()
    message(WARNING "XercesC not through find_package found. Used linking with 'xerces-c'.")
    set(XERCES_LIB xerces-c)
endif()
target_link_libraries(molsim_core
        PUBLIC
        ${XERCES_LIB}
        spdlog::spdlog
        )

target_compile_options(molsim_core PRIVATE
        $<$<CXX_COMPILER_ID:GNU>:-Wall>
        $<$<CXX_COMPILER_ID:Intel>:-w3 -wd383,981,1418,1572,2259>
        )

# ─────────────────────────────────────  Executable
add_executable(MolSim src/MolSim.cpp)
target_link_libraries(MolSim PRIVATE molsim_core)

# ─────────────────────────────────────  dependent Third­packets (local cmake-modules)
list(APPEND CMAKE_MODULE_PATH ${PROJECT_SOURCE_DIR}/cmake/modules)
include(spdlog)           # install spdlog::spdlog
include(doxygen)
include(fetchGoogleTest)

enable_testing()
add_subdirectory(tests)

# ───────────────────────────────────── Profiling with gprof with RelWithDebInfo
if(CMAKE_BUILD_TYPE STREQUAL "RelWithDebInfo" AND NOT MSVC)
    message(STATUS "activating Profiling: Set -O3 and -pg for gprof")
    foreach(tgt molsim_core MolSim)
        target_compile_options(${tgt} PRIVATE -O3 -pg)
        target_link_options(${tgt} PRIVATE -pg)
    endforeach()
endif()

#───────────────────────────────────── OpenMP
find_package(OpenMP 3.0)

if(OpenMP_CXX_FOUND)
    message(STATUS "OpenMP found – enabling parallelization")
    target_link_libraries(MolSim PRIVATE OpenMP::OpenMP_CXX)
    target_link_libraries(molsim_core PRIVATE OpenMP::OpenMP_CXX)
    target_link_libraries(ParticleContainerTest PRIVATE OpenMP::OpenMP_CXX)
endif()
# make doc_doxygen optional if someone does not have / like doxygen

# create CMake build option for the target.
option(BUILD_DOCS "Enable generation of documentation with Doxygen" ON)


# Add a custom target for building the documentation.
if(BUILD_DOCS)
    find_package(Doxygen REQUIRED)

    set(DOXYGEN_IN ${CMAKE_CURRENT_SOURCE_DIR}/Doxyfile)

    add_custom_target(doc_doxygen
            COMMAND ${DOXYGEN_EXECUTABLE} ${DOXYGEN_IN}
            WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}
            COMMENT "Generating API documentation with Doxygen"
            VERBATIM
    )
endif()
cmake_minimum_required(VERSION 3.18)

project(OpenMMSCAASPlugin LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

# Gate the CUDA kernel on a CMake option so the plugin can be built on hosts
# without a CUDA toolkit (e.g. the GitHub Actions smoke CI runner). Default ON
# so local / production builds continue to pick it up automatically.
option(SCAAS_ENABLE_CUDA "Build the SCAAS CUDA kernel sources" ON)

find_package(OpenMM CONFIG QUIET)

if(NOT TARGET OpenMM::OpenMM)
    find_path(OPENMM_INCLUDE_DIR
        NAMES openmm/OpenMM.h OpenMM.h
        HINTS
            ENV CONDA_PREFIX
        PATH_SUFFIXES include
    )

    find_library(OPENMM_LIBRARY
        NAMES OpenMM
        HINTS
            ENV CONDA_PREFIX
        PATH_SUFFIXES lib
    )

    if(NOT OPENMM_INCLUDE_DIR OR NOT OPENMM_LIBRARY)
        message(FATAL_ERROR
            "OpenMM headers/libraries not found. "
            "Set OpenMM_DIR or ensure CONDA_PREFIX contains include/openmm and libOpenMM."
        )
    endif()

    add_library(OpenMM::OpenMM UNKNOWN IMPORTED)
    set_target_properties(OpenMM::OpenMM PROPERTIES
        IMPORTED_LOCATION "${OPENMM_LIBRARY}"
        INTERFACE_INCLUDE_DIRECTORIES "${OPENMM_INCLUDE_DIR}"
    )
endif()

set(SCAAS_PLUGIN_SOURCES
    src/SCAASPlugin.cpp
    src/SCAASReferenceUpdate.cpp
    src/SCAASPolarizationForce.cpp
)
if(SCAAS_ENABLE_CUDA)
    list(APPEND SCAAS_PLUGIN_SOURCES src/SCAASCudaCustomCompoundBondKernel.cpp)
endif()

add_library(OpenMMSCAASPlugin SHARED ${SCAAS_PLUGIN_SOURCES})

if(NOT SCAAS_ENABLE_CUDA)
    target_compile_definitions(OpenMMSCAASPlugin PRIVATE SCAAS_CUDA_DISABLED)
endif()

target_include_directories(OpenMMSCAASPlugin
    PUBLIC
        $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
        $<INSTALL_INTERFACE:include>
)

target_link_libraries(OpenMMSCAASPlugin PRIVATE OpenMM::OpenMM)

if(SCAAS_ENABLE_CUDA)
    find_library(OPENMM_CUDA_LIBRARY
        NAMES OpenMMCUDA
        HINTS
            ENV CONDA_PREFIX
        PATH_SUFFIXES lib
    )

    if(OPENMM_CUDA_LIBRARY)
        target_link_libraries(OpenMMSCAASPlugin PRIVATE "${OPENMM_CUDA_LIBRARY}")
    endif()
endif()

set_target_properties(OpenMMSCAASPlugin PROPERTIES
    OUTPUT_NAME OpenMMSCAAS
    POSITION_INDEPENDENT_CODE ON
)

install(TARGETS OpenMMSCAASPlugin
    LIBRARY DESTINATION lib
    RUNTIME DESTINATION bin
    ARCHIVE DESTINATION lib
)

install(FILES include/openmm/SCAASPolarizationForce.h DESTINATION include/openmm)

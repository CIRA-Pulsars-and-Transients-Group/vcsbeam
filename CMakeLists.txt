cmake_minimum_required(VERSION 3.15)

# Without this, CMake would ignore CMAKE_CUDA_ARCHITECTURES (policy CMP0104)
if(POLICY CMP0104)
    cmake_policy(SET CMP0104 NEW)
endif()

# Define CMake options to choose the GPU flavour
# TODO: Is there a way to make sure these are required and mutually exclusive?
option(USE_CUDA "Compile the code with NVIDIA GPU support." OFF)
option(USE_HIP "Compile the code with AMD GPU support." OFF)
option(USE_OPENMP "Compile with OpenMP enabled." ON)

# The C sources include the HIP headers, which only a ROCm (clang-based)
# compiler can read, and CMake before 3.21 has no HIP language, so the GPU
# sources must be compiled as C++. In those cases, use hipcc as the C (and C++)
# compiler, unless the compilers were chosen explicitly. This has to happen
# before the project is declared, which is when the compilers are determined.
if(USE_HIP)
    find_program(VCSBEAM_HIPCC hipcc
        HINTS ENV ROCM_PATH ENV HIP_PATH /opt/rocm
        PATH_SUFFIXES bin)
    if(NOT CMAKE_C_COMPILER AND NOT DEFINED ENV{CC} AND VCSBEAM_HIPCC)
        set(CMAKE_C_COMPILER "${VCSBEAM_HIPCC}")
    endif()
    if(CMAKE_VERSION VERSION_LESS 3.21 AND
       NOT CMAKE_CXX_COMPILER AND NOT DEFINED ENV{CXX} AND VCSBEAM_HIPCC)
        set(CMAKE_CXX_COMPILER "${VCSBEAM_HIPCC}")
    endif()
endif()

project(vcsbeam)

# Without a build type, CMake adds no optimisation flags at all, so default to
# an optimised build.
if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
    set(CMAKE_BUILD_TYPE Release CACHE STRING
        "Choose the type of build (Release, RelWithDebInfo, Debug, ...)" FORCE)
endif()

# The GPU architectures to build for, as a semicolon-separated list. For CUDA,
# these are compute capabilities (e.g. "80;90"); for HIP, these are gfx names
# (e.g. "gfx90a;gfx942"). If this is not given, a generic build is made that
# does not depend on the GPU (if any) in the build machine:
#   CUDA: all major architectures (CMake >= 3.23; otherwise nvcc's default)
#   HIP:  gfx90a and gfx942, unless CMAKE_HIP_ARCHITECTURES is set or
#         --offload-arch is in CMAKE_HIP_FLAGS (CMAKE_CXX_FLAGS without the
#         HIP language)
set(GPU_ARCHITECTURES "" CACHE STRING "GPU architectures to build for (default: generic)")

# Find packages needed
set(CMAKE_MODULE_PATH ${CMAKE_MODULE_PATH} "${CMAKE_SOURCE_DIR}/cmake/Modules/")
find_package(MWALIB REQUIRED)
find_package(MPI REQUIRED)
find_package(PAL REQUIRED)
find_package(CFITSIO REQUIRED)
find_package(PSRFITS_UTILS REQUIRED)
find_package(HYPERBEAM REQUIRED)
find_package(VDIFIO REQUIRED)
find_package(XGPU)

# Enable the support and relevant compiliation flags/config for the selected GPU language
if(USE_CUDA)
    # The architectures must be chosen before the CUDA language is enabled
    if(GPU_ARCHITECTURES)
        set(CMAKE_CUDA_ARCHITECTURES "${GPU_ARCHITECTURES}")
    elseif(NOT CMAKE_CUDA_ARCHITECTURES)
        if(NOT CMAKE_VERSION VERSION_LESS 3.23)
            set(CMAKE_CUDA_ARCHITECTURES "all-major")
        endif()
    endif()
    enable_language(CUDA C CXX)
    add_definitions("-D__NVCC__")
    set(GPU_FFTLIB cufft)
    message(STATUS "CUDA generation enabled.")
    if(CMAKE_CUDA_ARCHITECTURES)
        message(NOTICE "Building for CUDA architectures: ${CMAKE_CUDA_ARCHITECTURES}")
    else()
        message(NOTICE "Building for the default CUDA architecture of nvcc "
                "(set GPU_ARCHITECTURES to choose others).")
    endif()
elseif(USE_HIP)
    set(GPU_FFTLIB hipfft)
    add_definitions("-D__HIP_PLATFORM_AMD__ -D__HIPCC__")
    message(STATUS "HIP generation enabled.")

    # Choose the GPU architectures
    if(GPU_ARCHITECTURES)
        set(_hip_architectures "${GPU_ARCHITECTURES}")
    elseif(CMAKE_HIP_ARCHITECTURES)
        set(_hip_architectures "${CMAKE_HIP_ARCHITECTURES}")
    elseif(NOT CMAKE_CXX_FLAGS MATCHES "--offload-arch" AND
           NOT CMAKE_HIP_FLAGS MATCHES "--offload-arch")
        set(_hip_architectures "gfx90a;gfx942")
    endif()

    # The C sources include the HIP headers, which only a ROCm (clang-based)
    # compiler can read (e.g. -DCMAKE_C_COMPILER=hipcc)
    if(NOT CMAKE_C_COMPILER_ID STREQUAL "Clang")
        message(WARNING "The C compiler (${CMAKE_C_COMPILER}) is not clang-based. "
                "The C sources include the HIP headers, so USE_HIP needs "
                "-DCMAKE_C_COMPILER=[path to hipcc or the ROCm clang].")
    endif()

    if(NOT CMAKE_VERSION VERSION_LESS 3.21)
        # Use CMake's native HIP language for the GPU sources (CMake >= 3.21).
        # The architectures must be chosen before the language is enabled.
        set(VCSBEAM_HIP_LANGUAGE ON)
        if(NOT CMAKE_HIP_ARCHITECTURES AND _hip_architectures)
            set(CMAKE_HIP_ARCHITECTURES "${_hip_architectures}")
        endif()
        enable_language(HIP)
        if(NOT CMAKE_HIP_COMPILER_ID STREQUAL "Clang")
            message(FATAL_ERROR "The HIP compiler (${CMAKE_HIP_COMPILER}) is not "
                    "clang-based. Point CMAKE_HIP_COMPILER at the ROCm clang++ "
                    "or hipcc.")
        endif()
        message(STATUS "HIP compiler: ${CMAKE_HIP_COMPILER}")
        if(CMAKE_HIP_ARCHITECTURES)
            message(NOTICE "Building for HIP architectures: ${CMAKE_HIP_ARCHITECTURES}")
        else()
            message(NOTICE "Using the --offload-arch given in CMAKE_HIP_FLAGS.")
        endif()
    else()
        # Older CMake has no HIP language: the GPU sources are compiled as C++,
        # so the C++ compiler itself must be hipcc.
        if(NOT CMAKE_CXX_COMPILER MATCHES "hipcc" AND
           NOT CMAKE_CXX_COMPILER_ID STREQUAL "Clang")
            message(FATAL_ERROR "Without the HIP language (CMake < 3.21), "
                    "USE_HIP needs hipcc as the C++ compiler, but hipcc was not "
                    "found. Set -DCMAKE_CXX_COMPILER=[path to hipcc].")
        endif()
        # CMAKE_HIP_FLAGS is only used by the HIP language, so pass it on
        # (together with the architectures) to the C++ compiler instead
        if(CMAKE_HIP_FLAGS)
            string(APPEND CMAKE_CXX_FLAGS " ${CMAKE_HIP_FLAGS}")
        endif()
        foreach(_arch IN LISTS _hip_architectures)
            string(APPEND CMAKE_CXX_FLAGS " --offload-arch=${_arch}")
        endforeach()
        if(_hip_architectures)
            message(NOTICE "Building for HIP architectures: ${_hip_architectures}")
        else()
            message(NOTICE "Using the --offload-arch given in CMAKE_CXX_FLAGS.")
        endif()
    endif()
else()
    message(FATAL_ERROR "Either USE_CUDA=ON or USE_HIP=ON must be specified.")
endif()

# The optimised build types (Release, RelWithDebInfo and MinSizeRel) normally
# define NDEBUG, which disables assert(). The assertions here check the command
# line, so keep them enabled (the optimisation flags are otherwise unchanged).
# This is done once all of the languages have been enabled.
string(TOUPPER "${CMAKE_BUILD_TYPE}" _build_type_upper)
set(_ndebug_removed FALSE)
foreach(_config RELEASE RELWITHDEBINFO MINSIZEREL)
    foreach(_lang C CXX CUDA HIP)
        set(_flags_var CMAKE_${_lang}_FLAGS_${_config})
        if(DEFINED ${_flags_var} AND ${_flags_var} MATCHES "-DNDEBUG")
            string(REPLACE "-DNDEBUG" "" _flags "${${_flags_var}}")
            string(STRIP "${_flags}" _flags)
            set(${_flags_var} "${_flags}")
            if(CMAKE_CONFIGURATION_TYPES OR _config STREQUAL _build_type_upper)
                set(_ndebug_removed TRUE)
            endif()
        endif()
    endforeach()
endforeach()
if(_ndebug_removed)
    message(NOTICE "NOT defining NDEBUG for this ${CMAKE_BUILD_TYPE} build, so "
            "assert() stays enabled (this differs from CMake's usual flags).")
endif()

# Set up version number from Git, unless it was given (with
# -DVCSBEAM_VERSION=...), e.g. when building from a source archive or with a
# package manager
if(NOT VCSBEAM_VERSION)
    execute_process(
      COMMAND bash -c "git describe --tags --long | sed 's/-/./' | sed 's/-g/_/'"
      WORKING_DIRECTORY ${CMAKE_SOURCE_DIR}
      OUTPUT_VARIABLE VCSBEAM_VERSION
      OUTPUT_STRIP_TRAILING_WHITESPACE
      ERROR_QUIET
    )
endif()
# Without a version, the VCSBEAM_VERSION macro would be missing from vcsbeam.h
if(NOT VCSBEAM_VERSION)
    set(VCSBEAM_VERSION "unknown")
    message(WARNING "Could not determine the VCSBeam version from Git (no tags, "
            "or not a Git checkout). Set it with -DVCSBEAM_VERSION=...")
endif()
message(STATUS "VCSBeam ${VCSBEAM_VERSION}")


# Ensure that runtime files have an installation path
if(NOT RUNTIME_DIR)
    set(RUNTIME_DIR ${CMAKE_INSTALL_PREFIX}/bin/vcsbeam_runtime)
endif()
message(NOTICE "Runtime files will be installed in ${RUNTIME_DIR}")

# Collect the source files without GPU kernels
file(GLOB vcsbeam_c_sources 
    "src/ascii_header.c"
    "src/performance.c"
    "src/filter.c"
    "src/jones.c"
    "src/buffer.c"
    "src/calibration.c"
    "src/metadata.c"
)

# Collect the source files _with_ GPU kernels
file(GLOB vcsbeam_gpu_sources 
    "src/form_beam.cpp"
    "src/pfb.cpp"
)

if(USE_CUDA)
    # This sets the .cpp files, containing the kernels, as the targetted source files
    # for the CUDA compiler (rather than the typical .cu extensions).
    set_source_files_properties(${vcsbeam_gpu_sources} PROPERTIES LANGUAGE CUDA)
endif()

if(VCSBEAM_HIP_LANGUAGE)
    # Likewise, compile the .cpp files containing the kernels with the HIP compiler.
    set_source_files_properties(${vcsbeam_gpu_sources} PROPERTIES LANGUAGE HIP)
endif()

# Generate the core package library
add_library(vcsbeam STATIC
    ${vcsbeam_c_sources}
    ${vcsbeam_gpu_sources}
)

if(USE_OPENMP)
    find_package(OpenMP REQUIRED)
    target_link_libraries(vcsbeam OpenMP::OpenMP_C OpenMP::OpenMP_CXX)
endif()
# Various gates defining which source files should be available based on
# which dependencies were found on the system.
if(MPI_FOUND AND PAL_FOUND AND PSRFITS_UTILS_FOUND)
    target_sources(vcsbeam PRIVATE "src/beam_psrfits.c")
endif()

if(PAL_FOUND)
    target_sources(vcsbeam PRIVATE "src/geometry.c")
endif()

if(VDIFIO_FOUND)
    target_sources(vcsbeam PRIVATE "src/beam_vdif.c")
endif()

if(HYPERBEAM_FOUND)
    target_sources(vcsbeam PRIVATE "src/primary_beam.c")
endif()

# Define required components/places to look when compiling parts...
target_include_directories(vcsbeam PUBLIC
    ${PSRFITS_UTILS_INCLUDE_DIR}
    ${VDIFIO_INCLUDE_DIR}
    ${CFITSIO_INCLUDE_DIR}
    ${PAL_INCLUDE_DIR}
    ${HYPERBEAM_INCLUDE_DIR}
    ${MWALIB_INCLUDE_DIR}
    ${MPI_INCLUDE_PATH}
    ${CMAKE_BINARY_DIR})

target_link_libraries(vcsbeam
    ${PSRFITS_UTILS_LIBRARY}
    ${VDIFIO_LIBRARY}
    ${CFITSIO_LIBRARY}
    ${PAL_LIBRARY}
    ${M_LIBRARY}
    ${HYPERBEAM_LIB}
    ${MWALIB_LIB}
    ${MPI_C_LIBRARIES}
    ${GPU_FFTLIB})

# Add files/directories to build with
configure_file(include/vcsbeam.h.in ${CMAKE_BINARY_DIR}/vcsbeam.h)

# The header is generated in the build directory, so give its full path. This
# has to be set before install(TARGETS), which reads it.
set_target_properties(vcsbeam
    PROPERTIES PUBLIC_HEADER "${CMAKE_BINARY_DIR}/vcsbeam.h"
)

# ... And where to install things at the end
install(TARGETS vcsbeam
    LIBRARY DESTINATION lib
    PUBLIC_HEADER DESTINATION include)

# Add paths to hints for package finding and source compilation/linking
include_directories("src/")

add_subdirectory(app)
add_subdirectory(utils)

# xGPU is a CUDA library, so the offline correlator is only built for NVIDIA GPUs
if(USE_CUDA AND XGPU_FOUND AND CFITSIO_FOUND)
    add_subdirectory(offline_correlator)
endif()


# Install any necessary data files in the required location
install(FILES pq_phase_correction.txt
    pfb_filter/MIRROR.dat
    pfb_filter/LSQ12.dat
    pfb_filter/FINEPFB.dat
    DESTINATION ${RUNTIME_DIR})


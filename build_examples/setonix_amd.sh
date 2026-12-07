#!/bin/bash -l
#
# Example: build and install VCSBeam for the AMD GPUs (MI250X) on Setonix.
#
# This follows the Spack recipe for VCSBeam (the same cmake options, and the
# same dependencies), but uses the modules that are already installed on
# Setonix instead of building the dependencies with Spack.
#
# Usage (from anywhere; the build directory is created in the current directory):
#
#     bash /path/to/vcsbeam/build_examples/setonix_amd.sh
#
# Settings that can be overridden in the environment:
#
#     INSTALL_DIR  Where to install (default: ./install)
#     BUILD_DIR    Where to build (default: ./build)
#     GPU_ARCH     The AMD GPU architecture (default: gfx90a, the MI250X)
#     BEAM_FILE    The MWA FEE beam file for mwa_hyperbeam
#     JOBS         The number of parallel make jobs (default: 12)
#     DRY_RUN      If set, only print the commands, instead of running them
#
# The module versions below are those of the Spack recipe for VCSBeam, which
# are the ones VCSBeam is tested with. The names of the installed modules may
# also include a hash, or differ in other ways: check with "module avail" and
# edit the list to match. mwa_hyperbeam must be built for ROCm (not the CPU-only
# build), and cfitsio with bzip2 and reentrant support.

set -euo pipefail

SRC_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
INSTALL_DIR="${INSTALL_DIR:-${PWD}/install}"
BUILD_DIR="${BUILD_DIR:-${PWD}/build}"
GPU_ARCH="${GPU_ARCH:-gfx90a}"
BEAM_FILE="${BEAM_FILE:-/scratch/references/mwa/beam-models/mwa_full_embedded_element_pattern.h5}"
JOBS="${JOBS:-12}"

# EDIT: the modules to load (cmake must be 3.28 or later)
MODULES=(
    cmake/3.31.9
    rocm/7.0.1
    mwalib/3.0.2
    cfitsio/3.49  # with reentrant support
    hyperbeam/0.13.1
    pal/0.9.8
    psrfits-utils/2026-09-14
    vdifio/master
)

run() {
    echo "+ $*"
    if [ -z "${DRY_RUN:-}" ]; then
        "$@"
    fi
}

# ---- Environment ----
if [ -z "${DRY_RUN:-}" ]; then
    module load "${MODULES[@]}"
else
    echo "+ module load ${MODULES[*]}"
fi

if [ -z "${DRY_RUN:-}" ]; then
    command -v hipcc > /dev/null || { echo "error: hipcc not found (is rocm loaded?)" >&2; exit 1; }
    [ -f "${BEAM_FILE}" ] || { echo "error: BEAM_FILE '${BEAM_FILE}' does not exist" >&2; exit 1; }
    # VCSBeam needs cmake 3.28 or later
    cmake_version="$(cmake --version | head -n 1 | awk '{print $3}')"
    if [ "$(printf '%s\n' 3.28 "${cmake_version}" | sort -V | head -n 1)" != "3.28" ]; then
        echo "error: cmake ${cmake_version} found, but 3.28 or later is needed" >&2
        exit 1
    fi
fi

# ---- Dependency hints (only for the Pawsey modules that provide them) ----
hints=()
[ -n "${PAWSEY_PAL_HOME:-}" ] && hints+=("-DPAL_ROOT_DIR=${PAWSEY_PAL_HOME}")
[ -n "${PAWSEY_PSRFITS_UTILS_HOME:-}" ] && hints+=("-DPSRFITS_UTILS_ROOT_DIR=${PAWSEY_PSRFITS_UTILS_HOME}")

# ---- Configure, build and install ----
mkdir -p "${BUILD_DIR}"
cd "${BUILD_DIR}"

# hipcc is the C compiler because the C sources include the HIP headers. The GPU
# sources are compiled with CMake's HIP language (using hipcc as the compiler).
# -O3 comes from the Release build type.
run cmake "${SRC_DIR}" \
    -DUSE_HIP=ON \
    -DUSE_OPENMP=ON \
    -DCMAKE_BUILD_TYPE=Release \
    -DCMAKE_INSTALL_PREFIX="${INSTALL_DIR}" \
    -DCMAKE_C_COMPILER=hipcc \
    -DCMAKE_C_FLAGS="-I${ROCM_PATH:-/opt/rocm}/include" \
    -DCMAKE_HIP_COMPILER=hipcc \
    -DCMAKE_HIP_FLAGS="-munsafe-fp-atomics" \
    -DGPU_ARCHITECTURES="${GPU_ARCH}" \
    -DHYPERBEAM_HDF5="${BEAM_FILE}" \
    ${hints[@]+"${hints[@]}"}

run make VERBOSE=1 -j "${JOBS}"
run make install

echo "VCSBeam installed in ${INSTALL_DIR}"

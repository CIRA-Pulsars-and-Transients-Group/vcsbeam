#!/bin/bash -l
#
# Example: build VCSBeam, and all of the software that it depends on, for the
# NVIDIA GPUs (A100) on OzSTAR. The software is installed in its own module
# environment, with one Lmod modulefile for each package:
#
#     ${ROOT}/software/<name>/<version>/       the installations
#     ${ROOT}/modulefiles/<name>/<version>.lua  the Lmod modulefiles
#     ${BUILD_ROOT}/<name>/<version>/           the sources and build files
#
# This follows the Spack recipe for VCSBeam (the same dependency versions and
# cmake options), but builds the dependencies directly. To use the result:
#
#     module use ${ROOT}/modulefiles
#     module load vcsbeam
#
# Usage:
#
#     bash /path/to/vcsbeam/build_examples/ozstar_nvidia.sh
#
# Settings that can be overridden in the environment:
#
#     ROOT        The module environment (default below)
#     BUILD_ROOT  Where the sources and build files go (default: ${ROOT}/build)
#     GPU_ARCH    The CUDA compute capability (default: 80, for the A100)
#     JOBS        The number of parallel make jobs (default: 8)
#     STEPS       The packages to build, in order (default: all of them)
#     FORCE       If set, rebuild packages that are already installed
#     USE_RUSTUP  If set, install Rust with rustup instead of loading RUST_MODULE
#     DRY_RUN     If set, only print what would be done
#
# The build needs network access, to download the sources (and the Rust crates
# that mwa_hyperbeam depends on).

set -euo pipefail

# ---- Settings ----
ROOT="${ROOT:-/fred/oz125/software/milan/gcc-14.2.0}"
BUILD_ROOT="${BUILD_ROOT:-${ROOT}/build}"
GPU_ARCH="${GPU_ARCH:-80}"
JOBS="${JOBS:-8}"
SRC_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"

SOFTWARE="${ROOT}/software"
MODULEFILES="${ROOT}/modulefiles"

# The system modules (EDIT if the names differ)
GCC_MODULE="gcc/14.2.0"
CUDA_MODULE="cuda/12.8.0"
MPI_MODULE="openmpi/5.0.7"
SYSTEM_MODULES=(
    "${GCC_MODULE}"
    "${CUDA_MODULE}"
    "${MPI_MODULE}"
    cmake/3.31.3
    git/2.49.0
    autotools/20240712
)

# Rust: the mwa_hyperbeam release below needs 1.85.0 or later. Either load a
# module, or (with USE_RUSTUP) install this version with rustup.
RUST_MODULE="rust/1.85.1"
RUST_VERSION="1.85.1"

# The versions of the dependencies (those of the Spack recipe)
ERFA_VERSION="2.0.1"
PAL_VERSION="0.9.8"
CFITSIO_VERSION="3.49"
PSRFITS_UTILS_VERSION="2026-09-14"
PSRFITS_UTILS_COMMIT="30d1d7b29717446f428315b887fe8cedf71fffff"
VDIFIO_VERSION="master"
MWALIB_VERSION="3.0.2"
MWALIB_VARIANT="linux-x86-64-v3"   # also: linux-x86-64 (any CPU), linux-x86-64-v2
HYPERBEAM_VERSION="0.13.1"
BEAM_URL="http://ws.mwatelescope.org/static/mwa_full_embedded_element_pattern.h5"
VCSBEAM_VERSION="$(git -C "${SRC_DIR}" describe --tags --always 2>/dev/null || echo dev)"
VCSBEAM_VERSION="${VCSBEAM_VERSION#v}"

ALL_STEPS="erfa pal cfitsio psrfits-utils vdifio mwalib hyperbeam vcsbeam"
STEPS="${STEPS:-${ALL_STEPS}}"

# ---- Helpers ----
log() { echo "==> $*"; }

run() {
    echo "+ $*"
    if [ -z "${DRY_RUN:-}" ]; then
        "$@"
    fi
}

# Run a command in a directory
in_dir() {
    local dir="$1"
    shift
    echo "+ (cd ${dir} && $*)"
    if [ -z "${DRY_RUN:-}" ]; then
        (cd "${dir}" && "$@")
    fi
}

prefix_of() { echo "${SOFTWARE}/$1/$2"; }
workdir_of() { echo "${BUILD_ROOT}/$1/$2"; }

fetch() {
    local url="$1" dest="$2"
    if [ -f "${dest}" ]; then
        echo "(already downloaded: ${dest})"
    else
        run curl -fL --retry 3 -o "${dest}" "${url}"
    fi
}

# Skip a package that is already installed (unless FORCE is set)
is_installed() {
    [ -z "${FORCE:-}" ] && [ -f "$(prefix_of "$1" "$2")/.installed" ]
}

mark_installed() {
    if [ -z "${DRY_RUN:-}" ]; then
        touch "$(prefix_of "$1" "$2")/.installed"
    fi
}

# Write an Lmod modulefile for a package:
#     write_modulefile NAME VERSION "DEPENDENCY MODULES" [EXTRA LUA...]
# The dependency modules (the system modules and the other packages that it was
# built against, e.g. "gcc/14.2.0 erfa/2.0.1") are loaded along with the package.
write_modulefile() {
    local name="$1" version="$2" deps="$3"
    shift 3
    local prefix file
    prefix="$(prefix_of "${name}" "${version}")"
    file="${MODULEFILES}/${name}/${version}.lua"
    log "Writing the modulefile ${file}"
    if [ -n "${DRY_RUN:-}" ]; then
        return
    fi
    mkdir -p "$(dirname "${file}")"
    {
        echo "local pkgName = \"${name}\""
        echo "local version = \"${version}\""
        echo "local base = \"${prefix}\""
        echo "whatis(pkgName .. \" \" .. version)"
        local dep
        for dep in ${deps}; do
            echo "depends_on(\"${dep}\")"
        done
        echo "if isDir(pathJoin(base, \"bin\")) then prepend_path(\"PATH\", pathJoin(base, \"bin\")) end"
        echo "if isDir(pathJoin(base, \"lib\")) then"
        echo "    prepend_path(\"LD_LIBRARY_PATH\", pathJoin(base, \"lib\"))"
        echo "    prepend_path(\"LIBRARY_PATH\", pathJoin(base, \"lib\"))"
        echo "end"
        echo "if isDir(pathJoin(base, \"include\")) then prepend_path(\"CPATH\", pathJoin(base, \"include\")) end"
        echo "prepend_path(\"CMAKE_PREFIX_PATH\", base)"
        for line in "$@"; do
            echo "${line}"
        done
    } > "${file}"
}

# ---- The system modules and Rust ----
load_environment() {
    if [ -n "${DRY_RUN:-}" ] || [ -n "${SKIP_MODULES:-}" ]; then
        echo "+ module load ${SYSTEM_MODULES[*]}"
        return
    fi
    module load "${SYSTEM_MODULES[@]}"
}

setup_rust() {
    export CARGO_HOME="${BUILD_ROOT}/cargo"
    if [ -n "${USE_RUSTUP:-}" ]; then
        export RUSTUP_HOME="${BUILD_ROOT}/rustup"
        log "Installing Rust ${RUST_VERSION} with rustup"
        run mkdir -p "${CARGO_HOME}" "${RUSTUP_HOME}"
        if [ -z "${DRY_RUN:-}" ]; then
            curl -fsSL https://sh.rustup.rs | sh -s -- -y --no-modify-path \
                --profile minimal --default-toolchain "${RUST_VERSION}"
        fi
        export PATH="${CARGO_HOME}/bin:${PATH}"
    elif [ -n "${DRY_RUN:-}" ] || [ -n "${SKIP_MODULES:-}" ]; then
        echo "+ module load ${RUST_MODULE}"
    else
        module load "${RUST_MODULE}"
    fi
}

check_tools() {
    local tools=(curl tar xz make gcc git autoreconf libtoolize)
    case " ${STEPS} " in
        *" hyperbeam "*|*" vcsbeam "*) tools+=(cmake nvcc mpicc) ;;
    esac
    case " ${STEPS} " in
        *" hyperbeam "*) tools+=(cargo) ;;
    esac
    local missing=0
    for tool in "${tools[@]}"; do
        if ! command -v "${tool}" > /dev/null; then
            echo "error: ${tool} not found" >&2
            missing=1
        fi
    done
    [ "${missing}" -eq 0 ] || exit 1
}

# ---- The packages ----
build_erfa() {
    local v="${ERFA_VERSION}" prefix work
    prefix="$(prefix_of erfa "${v}")"
    work="$(workdir_of erfa "${v}")"
    run mkdir -p "${work}" "${prefix}"
    fetch "https://github.com/liberfa/erfa/releases/download/v${v}/erfa-${v}.tar.xz" "${work}/erfa-${v}.tar.xz"
    in_dir "${work}" tar xf "erfa-${v}.tar.xz"
    # The release has no configure script
    in_dir "${work}/erfa-${v}" ./bootstrap.sh
    in_dir "${work}/erfa-${v}" ./configure --prefix="${prefix}" LDFLAGS="-Wl,-rpath,${prefix}/lib"
    in_dir "${work}/erfa-${v}" make -j "${JOBS}"
    in_dir "${work}/erfa-${v}" make install
}

build_pal() {
    local v="${PAL_VERSION}" prefix work erfa
    prefix="$(prefix_of pal "${v}")"
    work="$(workdir_of pal "${v}")"
    erfa="$(prefix_of erfa "${ERFA_VERSION}")"
    run mkdir -p "${work}" "${prefix}"
    fetch "https://github.com/Starlink/pal/releases/download/v${v}/pal-${v}.tar.gz" "${work}/pal-${v}.tar.gz"
    in_dir "${work}" tar xzf "pal-${v}.tar.gz"
    # (the rpath is for liberfa)
    in_dir "${work}/pal-${v}" ./configure --prefix="${prefix}" --with-erfa="${erfa}" \
        LDFLAGS="-Wl,-rpath,${erfa}/lib -Wl,-rpath,${prefix}/lib"
    in_dir "${work}/pal-${v}" make -j "${JOBS}"
    in_dir "${work}/pal-${v}" make install
}

build_cfitsio() {
    local v="${CFITSIO_VERSION}" prefix work bzip2=()
    prefix="$(prefix_of cfitsio "${v}")"
    work="$(workdir_of cfitsio "${v}")"
    run mkdir -p "${work}" "${prefix}"
    fetch "https://heasarc.gsfc.nasa.gov/FTP/software/fitsio/c/cfitsio-${v}.tar.gz" "${work}/cfitsio-${v}.tar.gz"
    in_dir "${work}" tar xzf "cfitsio-${v}.tar.gz"
    if [ -f /usr/include/bzlib.h ]; then
        bzip2=(--with-bzip2)
    else
        echo "warning: bzlib.h not found, so cfitsio is built without bzip2 support" >&2
    fi
    in_dir "${work}/cfitsio-${v}" ./configure --prefix="${prefix}" --enable-reentrant \
        ${bzip2[@]+"${bzip2[@]}"} LDFLAGS="-Wl,-rpath,${prefix}/lib"
    in_dir "${work}/cfitsio-${v}" make -j "${JOBS}" shared
    in_dir "${work}/cfitsio-${v}" make install
}

build_psrfits_utils() {
    local v="${PSRFITS_UTILS_VERSION}" prefix work cfitsio
    prefix="$(prefix_of psrfits-utils "${v}")"
    work="$(workdir_of psrfits-utils "${v}")"
    cfitsio="$(prefix_of cfitsio "${CFITSIO_VERSION}")"
    run mkdir -p "${work}" "${prefix}"
    if [ ! -d "${work}/psrfits_utils" ]; then
        run git clone https://github.com/scottransom/psrfits_utils.git "${work}/psrfits_utils"
    fi
    in_dir "${work}/psrfits_utils" git checkout "${PSRFITS_UTILS_COMMIT}"
    in_dir "${work}/psrfits_utils" ./prepare
    in_dir "${work}/psrfits_utils" ./configure --prefix="${prefix}" \
        CPPFLAGS="-I${cfitsio}/include" \
        LDFLAGS="-L${cfitsio}/lib -Wl,-rpath,${cfitsio}/lib -Wl,-rpath,${prefix}/lib"
    in_dir "${work}/psrfits_utils" make -j "${JOBS}"
    in_dir "${work}/psrfits_utils" make install
}

build_vdifio() {
    local v="${VDIFIO_VERSION}" prefix work
    prefix="$(prefix_of vdifio "${v}")"
    work="$(workdir_of vdifio "${v}")"
    run mkdir -p "${work}" "${prefix}"
    if [ ! -d "${work}/vdifio" ]; then
        run git clone https://github.com/demorest/vdifio.git "${work}/vdifio"
    fi
    in_dir "${work}/vdifio" git checkout "${v}"
    # The repository has no configure script, and the macros are in m4/
    in_dir "${work}/vdifio" autoreconf --install --force -Im4
    in_dir "${work}/vdifio" ./configure --prefix="${prefix}" --disable-python
    # Only the library and its headers are needed, not the utilities
    in_dir "${work}/vdifio" make -C src -j "${JOBS}"
    in_dir "${work}/vdifio" make -C src install
}

build_mwalib() {
    local v="${MWALIB_VERSION}" prefix work file
    prefix="$(prefix_of mwalib "${v}")"
    work="$(workdir_of mwalib "${v}")"
    file="mwalib-v${v}-${MWALIB_VARIANT}.tar.gz"
    run mkdir -p "${work}" "${prefix}/lib" "${prefix}/include"
    fetch "https://github.com/MWATelescope/mwalib/releases/download/v${v}/${file}" "${work}/${file}"
    in_dir "${work}" tar xzf "${file}"
    # The release is a flat archive of the library and its header
    run cp "${work}/mwalib.h" "${prefix}/include/"
    run cp "${work}/libmwalib.so" "${work}/libmwalib.a" "${prefix}/lib/"
}

build_hyperbeam() {
    local v="${HYPERBEAM_VERSION}" prefix work src
    prefix="$(prefix_of hyperbeam "${v}")"
    work="$(workdir_of hyperbeam "${v}")"
    src="${work}/mwa_hyperbeam-${v}"
    run mkdir -p "${work}" "${prefix}/lib" "${prefix}/include" "${prefix}/share"
    fetch "https://github.com/MWATelescope/mwa_hyperbeam/archive/refs/tags/v${v}.tar.gz" "${work}/v${v}.tar.gz"
    in_dir "${work}" tar xzf "v${v}.tar.gz"
    # CUDA (double precision) for the GPUs, with HDF5 built in, so that HDF5 is
    # not needed at run time
    export HYPERBEAM_CUDA_COMPUTE="${GPU_ARCH}"
    in_dir "${src}" cargo build --release --features=cuda,hdf5-static
    run cp "${src}/include/mwa_hyperbeam.h" "${prefix}/include/"
    run cp "${src}/target/release/libmwa_hyperbeam.so" "${src}/target/release/libmwa_hyperbeam.a" "${prefix}/lib/"
    # The beam file (its path is built into VCSBeam)
    fetch "${BEAM_URL}" "${prefix}/share/mwa_full_embedded_element_pattern.h5"
}

build_vcsbeam() {
    local v="${VCSBEAM_VERSION}" prefix work
    prefix="$(prefix_of vcsbeam "${v}")"
    work="$(workdir_of vcsbeam "${v}")"
    local pal cfitsio psr vdif mwalib hb
    pal="$(prefix_of pal "${PAL_VERSION}")"
    cfitsio="$(prefix_of cfitsio "${CFITSIO_VERSION}")"
    psr="$(prefix_of psrfits-utils "${PSRFITS_UTILS_VERSION}")"
    vdif="$(prefix_of vdifio "${VDIFIO_VERSION}")"
    mwalib="$(prefix_of mwalib "${MWALIB_VERSION}")"
    hb="$(prefix_of hyperbeam "${HYPERBEAM_VERSION}")"
    run mkdir -p "${work}" "${prefix}"
    # The dependencies are given directly, as in the Spack recipe. The rpath
    # (from the link paths) means that they are found at run time.
    in_dir "${work}" cmake "${SRC_DIR}" \
        -DUSE_CUDA=ON \
        -DUSE_OPENMP=ON \
        -DCMAKE_BUILD_TYPE=Release \
        -DCMAKE_INSTALL_PREFIX="${prefix}" \
        -DCMAKE_INSTALL_RPATH_USE_LINK_PATH=ON \
        -DGPU_ARCHITECTURES="${GPU_ARCH}" \
        -DHYPERBEAM_HDF5="${hb}/share/mwa_full_embedded_element_pattern.h5" \
        -DPAL_ROOT_DIR="${pal}" \
        -DPSRFITS_UTILS_ROOT_DIR="${psr}" \
        -DPAL_INCLUDE_DIR="${pal}/include;${pal}/include/star" \
        -DPSRFITS_UTILS_INCLUDE_DIR="${psr}/include;${psr}/include/psrfits_utils" \
        -DVDIFIO_INCLUDE_DIR="${vdif}/include" \
        -DCFITSIO_INCLUDE_DIR="${cfitsio}/include" \
        -DHYPERBEAM_INCLUDE_DIR="${hb}/include" \
        -DMWALIB_INCLUDE_DIR="${mwalib}/include" \
        -DPAL_LIBRARY="${pal}/lib/libpal.so" \
        -DPSRFITS_UTILS_LIBRARY="${psr}/lib/libpsrfits_utils.so" \
        -DVDIFIO_LIBRARY="${vdif}/lib/libvdifio.so" \
        -DCFITSIO_LIBRARY="${cfitsio}/lib/libcfitsio.so" \
        -DHYPERBEAM_LIB="${hb}/lib/libmwa_hyperbeam.so" \
        -DMWALIB_LIB="${mwalib}/lib/libmwalib.so"
    in_dir "${work}" make VERBOSE=1 -j "${JOBS}"
    in_dir "${work}" make install
}

# The modulefile for a package, after it has been built
modulefile_for() {
    case "$1" in
        erfa) write_modulefile erfa "${ERFA_VERSION}" "${GCC_MODULE}" ;;
        pal) write_modulefile pal "${PAL_VERSION}" \
                "${GCC_MODULE} erfa/${ERFA_VERSION}" ;;
        cfitsio) write_modulefile cfitsio "${CFITSIO_VERSION}" "${GCC_MODULE}" ;;
        psrfits-utils) write_modulefile psrfits-utils "${PSRFITS_UTILS_VERSION}" \
                "${GCC_MODULE} cfitsio/${CFITSIO_VERSION}" ;;
        vdifio) write_modulefile vdifio "${VDIFIO_VERSION}" "${GCC_MODULE}" ;;
        mwalib) write_modulefile mwalib "${MWALIB_VERSION}" "${GCC_MODULE}" ;;
        hyperbeam) write_modulefile hyperbeam "${HYPERBEAM_VERSION}" \
                "${GCC_MODULE} ${CUDA_MODULE}" ;;
        vcsbeam)
            write_modulefile vcsbeam "${VCSBEAM_VERSION}" \
                "${GCC_MODULE} ${CUDA_MODULE} ${MPI_MODULE} pal/${PAL_VERSION} cfitsio/${CFITSIO_VERSION} psrfits-utils/${PSRFITS_UTILS_VERSION} vdifio/${VDIFIO_VERSION} mwalib/${MWALIB_VERSION} hyperbeam/${HYPERBEAM_VERSION}" \
                "setenv(\"VCSBEAM_ROOT\", base)"
            ;;
    esac
}

version_for() {
    case "$1" in
        erfa) echo "${ERFA_VERSION}" ;;
        pal) echo "${PAL_VERSION}" ;;
        cfitsio) echo "${CFITSIO_VERSION}" ;;
        psrfits-utils) echo "${PSRFITS_UTILS_VERSION}" ;;
        vdifio) echo "${VDIFIO_VERSION}" ;;
        mwalib) echo "${MWALIB_VERSION}" ;;
        hyperbeam) echo "${HYPERBEAM_VERSION}" ;;
        vcsbeam) echo "${VCSBEAM_VERSION}" ;;
    esac
}

# ---- Main ----
load_environment
case " ${STEPS} " in
    *" hyperbeam "*) setup_rust ;;
esac
if [ -z "${DRY_RUN:-}" ]; then
    check_tools
fi

for step in ${STEPS}; do
    version="$(version_for "${step}")"
    if [ -z "${version}" ]; then
        echo "error: unknown step '${step}' (the steps are: ${ALL_STEPS})" >&2
        exit 1
    fi
    if is_installed "${step}" "${version}"; then
        log "${step} ${version} is already installed (set FORCE=1 to rebuild)"
        continue
    fi
    log "Building ${step} ${version}"
    "build_${step//-/_}"
    modulefile_for "${step}"
    mark_installed "${step}" "${version}"
done

log "Done. To use VCSBeam:"
echo "    module use ${MODULEFILES}"
echo "    module load vcsbeam"

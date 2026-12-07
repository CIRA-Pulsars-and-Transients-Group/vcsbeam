# Installation {#installationguide}

VCSBeam is designed to process high time resolution (HTR) data recorded by the
Voltage Capture System (VCS) subsystem of the Murchison Widefield Array (MWA)
telescope.
It consists of

1. A C library that can be used to create custom applications for processing
   VCS data,
1. A suite of programs (see [Applications](@ref installationapplications)
   below).

## Dependencies

VCSBeam can be built for NVIDIA GPUs (with CUDA) or for AMD GPUs (with HIP).
Exactly one of the two must be chosen when configuring the build (see
[Compiling](@ref installationcompiling) below).

- [cmake](https://cmake.org/) 3.28 or later
- A GPU toolchain (required), one of:
  - [CUDA](https://developer.nvidia.com/cuda-toolkit) for NVIDIA GPUs, which
    provides cuFFT
  - [HIP](https://rocm.docs.amd.com/projects/HIP/) (ROCm) for AMD GPUs, with
    `hipcc` and hipFFT
- MPI (required to configure the build, and used by the beamformers)
- OpenMP (optional, but on by default; used to read several seconds of data in
  parallel)
- [PAL](https://github.com/Starlink/pal)
- [cfitsio](https://heasarc.gsfc.nasa.gov/fitsio/)
- [psrfits\_utils](https://github.com/demorest/psrfits_utils)
- [mwa\_hyperbeam](https://github.com/mwatelescope/mwa_hyperbeam) (>=0.4.0)
- [mwalib](https://github.com/MWATelescope/mwalib)
- [vdifio](https://github.com/demorest/vdifio)
- [xGPU](https://github.com/GPU-correlators/xGPU) (optional; only needed for
  the offline correlator, which is only built for NVIDIA GPUs)

### Observations with more than 128 tiles

When the MWA was upgraded from 128T to 144T, any code that depended on the
legacy VCS data format tile ordering broke.
This was fixed in `vcsbeam` v4.1, but part of the solution also depended on a
[fix that was made in
`mwalib`](https://github.com/MWATelescope/mwalib/issues/58#event-9547619338).
Therefore, when processing observations with more than 128 tiles, make sure that
you use a `vcsbeam` version >= 4.1.0 which was built against an `mwalib` version
>= 0.16.4.

## Compiling {#installationcompiling}

Configure the build with cmake, choosing the GPU language with exactly one of
`-DUSE_CUDA=ON` or `-DUSE_HIP=ON`.
cmake will attempt to locate the dependencies automatically.

### NVIDIA (CUDA)

Assuming the dependencies are found, a typical (and minimal) cmake command is

```bash
mkdir -p build && cd build
cmake -DUSE_CUDA=ON \
      -DCMAKE_INSTALL_PREFIX=[target installation directory] \
      -DHYPERBEAM_HDF5=[path to mwa_full_embedded_element_pattern.h5] \
      ..
```

See [Choosing the GPU architectures](@ref installationgpuarch) below for how
to build for specific GPUs.

### AMD (HIP)

The GPU sources are compiled with cmake's native HIP language.
The C sources also include the HIP headers, so the C compiler must be a ROCm
(clang-based) compiler such as `hipcc`.
If `hipcc` is in your `PATH` (or in `ROCM_PATH`, `HIP_PATH` or `/opt/rocm`), it
is used automatically, unless you choose the compilers yourself.
For example, for the MI250X GPUs on Setonix (`gfx90a`):

```bash
mkdir -p build && cd build
cmake -DUSE_HIP=ON \
      -DCMAKE_C_COMPILER=hipcc \
      -DCMAKE_C_FLAGS="-I${ROCM_PATH}/include" \
      -DCMAKE_HIP_FLAGS="-munsafe-fp-atomics" \
      -DGPU_ARCHITECTURES=gfx90a \
      -DCMAKE_INSTALL_PREFIX=[target installation directory] \
      -DHYPERBEAM_HDF5=[path to mwa_full_embedded_element_pattern.h5] \
      ..
```

The `-munsafe-fp-atomics` flag allows the faster floating-point atomic
instructions on AMD GPUs.
If cmake cannot find the HIP compiler, give it with
`-DCMAKE_HIP_COMPILER=[path to hipcc or the ROCm clang++]`.

### Build type

If no `CMAKE_BUILD_TYPE` is given, an optimised `Release` build is made (`-O3`
for the C, C++, CUDA and HIP code).
Choose another build type with, e.g., `-DCMAKE_BUILD_TYPE=Debug` or
`-DCMAKE_BUILD_TYPE=RelWithDebInfo`.

cmake normally adds `-DNDEBUG` to the `Release`, `RelWithDebInfo` and
`MinSizeRel` build types, which disables `assert()`.
Because some of the checks of the command-line options are assertions, VCSBeam
removes `-DNDEBUG` from those three build types, so the assertions stay
enabled; the other flags are unchanged.
cmake prints a message saying so when it does this.

No CPU-specific optimisation is requested by default, so the build runs on any
CPU of the same architecture as the build machine.
If the code will run on the CPU that it is built on, flags such as
`-march=native` can be passed with `-DCMAKE_C_FLAGS="-march=native"` (and, for
CUDA, `-DCMAKE_CUDA_FLAGS="-Xcompiler -march=native"`).
This is not recommended if the build machine (e.g. a login node) has a
different CPU from the machine that runs the code.

### Choosing the GPU architectures {#installationgpuarch}

The GPU architectures to build for are given with `-DGPU_ARCHITECTURES`, as a
semicolon-separated list (quote it on the command line):

- For CUDA, these are compute capabilities, e.g.
  `-DGPU_ARCHITECTURES="80;90"`.
- For HIP, these are `gfx` names, e.g. `-DGPU_ARCHITECTURES="gfx90a;gfx942"`.

If it is not given, a generic build is made that does not depend on the GPU (if
any) in the build machine, so the code can be built on a login node and run
elsewhere:

- For CUDA, all major architectures are built.
  `-DCMAKE_CUDA_ARCHITECTURES` is also honoured.
- For HIP, `gfx90a` (MI200 series) and `gfx942` (MI300 series) are built. If
  `CMAKE_HIP_ARCHITECTURES` is set, or `--offload-arch` is already in
  `CMAKE_HIP_FLAGS`, that is used instead.

A generic build takes longer to compile than a build for one architecture.

### Example build scripts

The `build_examples/` directory of the source contains complete build scripts
that can be adapted to other systems:

- `setonix_amd.sh` builds VCSBeam for the AMD MI250X GPUs on Setonix, using the
  modules installed there (the same versions as the Spack recipe).
- `ozstar_nvidia.sh` builds VCSBeam for the NVIDIA A100 GPUs on OzSTAR. It also
  builds all of the dependencies from source, into their own set of Lmod
  modules.

The settings that can be changed are described at the top of each script, and
setting `DRY_RUN` prints the commands without running them.

### Dependencies in non-standard locations

The HYPERBEAM\_HDF5 file can be supplied upon request, if it is not provided as
part of the mwa\_hyperbeam library.
Without it, only the analytic primary beam model is available.

If some of the dependencies are in non-standard locations, cmake can be helped
either by setting an environment variable or by passing the equivalent cmake
variable (using the -DVARIABLE=value syntax):

| Dependency | Environment variable | cmake variable |
| --- | --- | --- |
| PAL | `PAL_DIR` | `PAL_ROOT_DIR` |
| cfitsio | `CFITSIO_DIR` | `CFITSIO_ROOT_DIR` |
| psrfits\_utils | `PSRFITS_UTILS` | `PSRFITS_UTILS_ROOT_DIR` |
| mwa\_hyperbeam | `HYPERBEAM` | `HYPERBEAM_ROOT` |
| mwalib | `MWALIB` | `MWALIB_ROOT` |
| vdifio | `VDIFIO` | `VDIFIO_ROOT_DIR` |
| xGPU | | `XGPU_ROOT_DIR` |

An environment variable takes precedence over the cmake variable.

Other optional variables can be set:

```bash
RUNTIME_DIR     -- Where to install runtime files (e.g. pq_phase_correction.txt)
USE_OPENMP      -- Build with OpenMP (default: ON)
VCSBEAM_VERSION -- The version string (default: from git describe)
```

### Compilation and installation

```bash
make
make install
```

## Applications {#installationapplications}

The following applications are built along with the vcsbeam library. The table
lists each application's dependencies ('Y' = required, 'C' = required only at
compile time):

| | GPU | MPI | PAL | cfitsio | psrfits | hyperbeam | mwalib | vdifio | xGPU |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `fine_pfb_offline` | Y | | | | | | Y | | |
| `make_mwa_incoh_beam` | Y | Y | | Y | Y | | Y | | |
| `make_mwa_tied_array_beam` | Y | Y | Y | Y | Y | Y | Y | Y | |
| `mwa_track_primary_beam_response` | C | | Y | | | Y | Y | | |
| `mwa_mwa_tied_array_beam_psf` | C | | Y | | | Y | Y | | |
| `offline_correlator` | Y | | | Y | | | C | | Y |

Only those applications use dependencies are all present will be compiled and
installed.

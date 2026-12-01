# ![VCSBeam logo](doc/images/logo_tiny.png) VCSBeam

[![Codacy Badge](https://app.codacy.com/project/badge/Grade/92fea04b2f1843188da4987526cf88f6)](https://www.codacy.com/gh/CIRA-Pulsars-and-Transients-Group/vcsbeam/dashboard?utm_source=github.com&amp;utm_medium=referral&amp;utm_content=CIRA-Pulsars-and-Transients-Group/vcsbeam&amp;utm_campaign=Badge_Grade)

VCSBeam is designed to process high time resolution (HTR) data recorded by the Voltage Capture System (VCS) subsystem of the Murchison Widefield Array (MWA) telescope.
It consists of

 1. A C library that can be used to create custom applications for processing VCS data,
 2. A suite of programs (see [Applications](@ref installationapplications) below).

## Installation

VCSBeam is built with cmake, for either NVIDIA (CUDA) or AMD (HIP) GPUs.
Exactly one of `-DUSE_CUDA=ON` or `-DUSE_HIP=ON` must be given.
The dependencies are the GPU toolchain, MPI, PAL, cfitsio, psrfits\_utils,
mwa\_hyperbeam, mwalib and vdifio (and, optionally, xGPU).

For NVIDIA GPUs:

```bash
mkdir -p build && cd build
cmake -DUSE_CUDA=ON \
      -DCMAKE_INSTALL_PREFIX=[target installation directory] \
      -DHYPERBEAM_HDF5=[path to mwa_full_embedded_element_pattern.h5] \
      ..
make
make install
```

For AMD GPUs:

```bash
mkdir -p build && cd build
cmake -DUSE_HIP=ON \
      -DCMAKE_C_COMPILER=hipcc -DCMAKE_HIP_FLAGS="-O3 -munsafe-fp-atomics" \
      -DGPU_ARCHITECTURES=[gfx architecture] \
      -DCMAKE_INSTALL_PREFIX=[target installation directory] \
      -DHYPERBEAM_HDF5=[path to mwa_full_embedded_element_pattern.h5] \
      ..
make
make install
```

The GPU architectures to build for can be chosen with
`-DGPU_ARCHITECTURES` (e.g. `"80;90"` for CUDA or `gfx90a` for HIP); if it is
not given, a generic build is made that does not depend on the GPU in the build
machine.
See [the Installation
Guide](https://cira-pulsars-and-transients-group.github.io/vcsbeam/installationguide.html)
for the full list of dependencies, how to point cmake at them, and more
detailed build options.

## Alternatives

A Docker image containing (a possibly deprecated version of) similar beamforming code can be found [here](https://cloud.docker.com/u/cirapulsarsandtransients/repository/docker/cirapulsarsandtransients/vcstools).

## Documentation

 - [High-level description and examples of use on Garrawarla](https://wiki.mwatelescope.org/display/MP/Processing+high+time+resolution+data+with+VCSBeam) -- (deprecated: all documentation will eventually move to the Doxygen link below).
 - [Doxygen-generated reference documentation](https://cira-pulsars-and-transients-group.github.io/vcsbeam/)

## Credit

You can reference this repository using: 
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.3762792.svg)](https://doi.org/10.5281/zenodo.3762792)

If you use the MWA beamformer, please give credit by citing:
[Ord et al. (2019)](https://ui.adsabs.harvard.edu/abs/2019PASA...36...30O/abstract)

If you used polarimetry, please give credit by citing: 
[Xue et al. (2019)](https://ui.adsabs.harvard.edu/abs/2019PASA...36...25X/abstract)

If you used the inverse PFB, please give credit by citing:
[McSweeney et al. (2020)](http://dx.doi.org/10.1017/pasa.2020.24)

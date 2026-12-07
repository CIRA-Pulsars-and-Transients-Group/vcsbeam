# ![VCSBeam logo](doc/images/logo_tiny.png) VCSBeam

[![Codacy Badge](https://app.codacy.com/project/badge/Grade/92fea04b2f1843188da4987526cf88f6)](https://www.codacy.com/gh/CIRA-Pulsars-and-Transients-Group/vcsbeam/dashboard?utm_source=github.com&amp;utm_medium=referral&amp;utm_content=CIRA-Pulsars-and-Transients-Group/vcsbeam&amp;utm_campaign=Badge_Grade)

VCSBeam is designed to process high time resolution (HTR) data recorded by the
Voltage Capture System (VCS) subsystem of the Murchison Widefield Array (MWA)
telescope.
It consists of

1. A C library that can be used to create custom applications for processing
   VCS data,
1. A suite of programs (see [Applications](#applications) below).

The full documentation, including an installation guide, a user's guide with
worked examples, and the mathematical description of the processing, is at
[the VCSBeam documentation][docs].

## Applications

The following applications are built along with the library:

- [`make_mwa_tied_array_beam`][tab]: forms calibrated tied-array beams towards
  one or more pointings, writing fine-channelised, full-Stokes PSRFITS and/or
  coarse-channelised VDIF output
- [`make_mwa_incoh_beam`][incoh]: forms the incoherent beam, writing PSRFITS
  output
- [`fine_pfb_offline`][pfb]: applies a polyphase filterbank to coarse-channelised
  (MWAX) data to make fine channels, and writes the result to file
- [`mwa_tied_array_beam_psf`][psf]: calculates the point spread function of a
  tied-array beam on a grid of positions around a pointing
- [`mwa_track_primary_beam_response`][track]: calculates the MWA primary beam
  response (and, optionally, the array factor) towards a target over time and
  frequency
- `offline_correlator`: correlates legacy VCS data with xGPU (only built for
  NVIDIA GPUs, and only if xGPU is found; stale and not actively used)

Each application's options, and examples of their use, are given in
[the documentation][docs].

[tab]: https://cira-pulsars-and-transients-group.github.io/vcsbeam/applicationsmakemwatiedarraybeam.html
[incoh]: https://cira-pulsars-and-transients-group.github.io/vcsbeam/applicationsmakemwaincohbeam.html
[pfb]: https://cira-pulsars-and-transients-group.github.io/vcsbeam/applicationsfinepfboffline.html
[psf]: https://cira-pulsars-and-transients-group.github.io/vcsbeam/applicationsmwatiedarraybeampsf.html
[track]: https://cira-pulsars-and-transients-group.github.io/vcsbeam/applicationsmwatrackprimarybeamresponse.html
[docs]: https://cira-pulsars-and-transients-group.github.io/vcsbeam/
[install]: https://cira-pulsars-and-transients-group.github.io/vcsbeam/installationguide.html

## Installation

VCSBeam is built with cmake (3.28 or later), for either NVIDIA (CUDA) or AMD
(HIP) GPUs.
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
      -DCMAKE_C_COMPILER=hipcc -DCMAKE_HIP_FLAGS="-munsafe-fp-atomics" \
      -DGPU_ARCHITECTURES=[gfx architecture] \
      -DCMAKE_INSTALL_PREFIX=[target installation directory] \
      -DHYPERBEAM_HDF5=[path to mwa_full_embedded_element_pattern.h5] \
      ..
make
make install
```

Complete example build scripts are in [`build_examples/`](build_examples/): one
for the AMD GPUs on Setonix (using the installed modules), and one for the
NVIDIA GPUs on OzSTAR (building all of the dependencies from source). See the
[installation guide][install] for the full details.

The GPU architectures to build for can be chosen with
`-DGPU_ARCHITECTURES` (e.g. `"80;90"` for CUDA or `gfx90a` for HIP); if it is
not given, a generic build is made that does not depend on the GPU in the build
machine.
See [the Installation Guide][install] for the full list of dependencies, how
to point cmake at them, and more detailed build options.

## Credit

You can reference this repository using:
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.3762792.svg)](https://doi.org/10.5281/zenodo.3762792)

If you use the MWA beamformer, please give credit by citing:
[Ord et al. (2019)](https://ui.adsabs.harvard.edu/abs/2019PASA...36...30O/abstract)

If you used polarimetry, please give credit by citing:
[Xue et al. (2019)](https://ui.adsabs.harvard.edu/abs/2019PASA...36...25X/abstract)

If you used the inverse PFB, please give credit by citing:
[McSweeney et al. (2020)](http://dx.doi.org/10.1017/pasa.2020.24)

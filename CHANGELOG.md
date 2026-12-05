# Changelog

## v0.3.0 — release candidate (2026-12-05)

- Optional M8-L/direct spline and Cartesian PAO derivative evaluation; legacy defaults retained.
- Direct Plane grid with Vectors, ThreePoints, Normal and Miller geometry; legacy DAT only.
- Experimental nonmagnetic single-species PAO-pair and radial-orbital kinetic-energy decomposition.
- PAO evaluation bug fixes and retention of v0.2.1 output quantity presets.
- Complete input/CLI skill and H/Na archived-field examples with reproducible inputs and plotting tools.
- C syntax checks, selector tests and HDF5=0 linked development build passed. Independent H resampling and matching-spline preparation passed. Optimized HDF5=1 build and shared-library resolution passed. Added direct atomic DAT plotting, tested with a synthetic format fixture and actual H fixed-DM output. The integrated four-rank volume/plane test passed (see docs/VALIDATION_V030.md).

## v0.2.1 — 2026-10-24

This maintenance release adds named presets for selecting local physical
quantities, available in both legacy dat/Cube and HDF5 output modes.

### Added

- `Output.Quantities all_scalar`, `all_vector`, and `all_tensor` to select
  entire categories of registered physical quantities.
- `Output.Quantities basic` for electron density, spin angular momentum,
  and (in noncollinear calculations) zeta potential.
- `Output.Quantities rcp` for kinetic energy density and local chemical
  potential.
- Composable presets and explicit quantity names, with spin-mode validation
  and preservation of the historical standalone `all` behavior.
- A complete quantity reference linked from the README, plus standalone
  quantity-selector regression tests.

### Compatibility

- The default `Output.Quantities all` and default legacy output remain
  unchanged.
- Existing explicit quantity selections remain supported.
- Spin-incompatible preset members are skipped; explicitly requesting an
  incompatible individual quantity is still an error.
- Selection affects quantity evaluation and output; shared grid preparation
  is unchanged.

## v0.2.0 — 2026-10-24

This release adds optional HDF5 output, output validation and conversion
utilities while preserving the established MPI calculation and default
legacy output. The v0.1.0 baseline is the previously published main branch.
Release tags are prepared locally before GitHub publication.

### Added

- Optional direct HDF5 writer, per-quantity HDF5 output selection, and
  converter to legacy dat, Cube and FieldCube.
- HDF5 float64/float32 selection, gzip configuration, chunk/block settings,
  input validation, and collision handling.
- Regression scripts for OpenMX fixtures, stress decomposition, HDF5 output,
  selected quantities and limited-memory execution.
- Updated public build, usage and test documentation.

### Fixed or improved

- OpenMX export and MPI-related error handling and compatibility.
- Stress tensor symmetric/antisymmetric decomposition and associated
  noncollinear/spin accumulation paths.
- Source and output compatibility checks for HDF5 and legacy files.

### Not included

- Experimental P3 asynchronous MPI_Irecv root-HDF5 double buffering.
- Experimental P4 LPT atom reallocation.
- P5/P6 atom-pair, orbital-pair and grid-point distributed task scheduling.

These optimization prototypes did not demonstrate a reliable overall
performance improvement on the available small-molecule cases, and are
kept separately for research rather than incorporated into the release.

### Limitations

- HDF5 writer selection requires a clean rebuild.
- The supplied build flags target an Intel MPI/MKL toolchain; other
  compiler stacks need configuration and validation.
- Fully reproducible test execution requires user-supplied OpenMX fixtures.

# FLPQ v0.3.0 — PAO reconstruction and direct plane evaluation

Based on v0.2.1. This release adds optional high-order radial PAO spline evaluation (M8-L), analytic Cartesian angular derivatives, legacy radial cutoff-margin control, direct arbitrary-plane evaluation, and experimental kinetic-energy density decomposition by PAO pair and radial orbital. The v0.2.1 physical-quantity presets, legacy defaults and existing volume output formats are retained.

## Users

- Use OpenMX-PAO-Resampler for M8-L preprocessing. The evaluator supports s through f; the independent complete PAO resampler additionally handles g.
- Plane mode supports Vectors, ThreePoints, Normal and Miller geometries; it evaluates 3D derivatives at 2D sample points. Legacy DAT only; not for volume integrals.
- Kinetic decomposition is experimental, restricted to one species, nonmagnetic primitive-basis direct planes and legacy output.
- See the full SKILL, input documentation and H/Na examples. Archived 512 x 512 atomic fields are supplied as signed kinetic-density and largest-stress-eigenvalue figures, not as new integrated FLPQ numerical results. The example plotting tool also reads actual single-atom square Cartesian plane DAT output.

## Checks completed

- C syntax checks, existing selector tests and HDF5=0 development link (-O0).
- Optimized Intel MPI/ICC/MKL build with HDF5=1; all shared-library dependencies resolved.
- Independent H resampling and matching-spline preparation from the companion package.
- Direct plane DAT reader/plot rendering with a synthetic format-only fixture.

## Integrated fixed-DM test

The optimized HDF5-enabled candidate completed a 4 MPI × 1 OpenMP hydrogen test without new SCF. Volume (32³) and direct plane (32²) agree for density, kinetic density, stress and stress eigensystem at all 1,024 common points to DAT precision. Maximum HDF5/DAT difference is 5.00e-10 across the tested fields and eigenvectors. Kinetic DM and orbital partition residuals are 1.70e-10 and 1.60e-10 a.u. respectively. The actual direct-plane DAT plotting workflow also succeeded. See [Validation](docs/VALIDATION_V030.md) and the atomic examples. This is a minimal nonmagnetic, single-atom test, not a new validation of every material, spin mode or geometry.

## Release scope

The minimal integrated test is complete. The release uses the tested calculation source unchanged. The maintainer has confirmed the rights to distribute the included additional source and atomic figures.

The parent GNU GPL version 3 license text and original source notices are retained. The included citation metadata uses existing FLPQ attribution. No DOI is claimed. PAO/VPS, raw SCF outputs, generated PAO tables, HPC fixtures and binaries are excluded.

# FLPQ v0.3.0-rc1 — local release candidate

Based on v0.2.1. This candidate adds optional high-order radial PAO spline evaluation (M8-L), analytic Cartesian angular derivatives, legacy radial cutoff-margin control, direct arbitrary-plane evaluation, and experimental kinetic-energy density decomposition by PAO pair and radial orbital. The v0.2.1 physical-quantity presets, legacy defaults and existing volume output formats are retained.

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

## Remaining before stable release

A minimal two-case H fixed-DM test (volume legacy/HDF5 and plane legacy/decomposition) is prepared, not submitted. Integrated MPI execution and numerical consistency of the combined code remain unverified. No new SCF is needed. Prior development evidence is reused; it does not replace integrated execution.

The parent GNU GPL version 3 license text and original source notices are retained. The included citation metadata uses existing FLPQ attribution. No DOI is claimed. PAO/VPS, raw SCF outputs, generated PAO tables, HPC fixtures and binaries are excluded. Publication requires the maintainer's approval.

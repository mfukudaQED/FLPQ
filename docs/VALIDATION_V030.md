# Integrated v0.3.0 fixed-density-matrix check

## Conditions

2026-12-05, tested candidate d689ca6 (v0.3.0-rc1). Intel MPI 2021.9 / ICC and MKL 2023.1, optimized HDF5=1 build; one node, 4 MPI ranks × 1 OpenMP thread. Existing nonmagnetic H SCF export (GGA-PBE, 300 Ry, 300 K, SOC off, H6.0-s2p1) and matching M8-L spline tables. No new SCF, PAO reconstruction or field calculation beyond the single approved two-case job.

- Volume: 20 bohr cubic cell, 32³ grid, origin (0,0,0), spacing 0.625 bohr, legacy and float64 gzip HDF5.
- Plane: Normal method, center (0.5,0.5,0.5) fractional, normal (0,0,1), size 20 × 20 bohr, 32² grid, legacy and experimental kinetic decomposition.
- Both use Spline/Cartesian and identical DM and coefficient data. Both logs contain the normal completion marker and all expected fields. Scheduler exit code was no longer available; the output and application logs were used to assess completion.

## Volume versus direct plane

All 1,024 points at z=10 bohr had matching DAT coordinates. Maximum absolute difference in printed values was zero for each of electron_density, kinetic_energy_density, stress (all nine elements), stress_diag (three eigenvalues and nine eigenvector components). This establishes agreement at the printed DAT precision, not bitwise equality of the underlying unrounded fields.

## HDF5 versus DAT

| Field | Maximum absolute difference |
|---|---:|
| Electron density | 3.58e-10 |
| Kinetic energy density | 1.68e-10 |
| Stress components | 5.60e-11 |
| Stress eigenvalues | 5.60e-11 |
| Stress eigenvectors | 5.00e-10 |

All HDF5 fields were finite. Components were aligned using the component-first HDF5 layout and legacy column-major tensor ordering. The differences are consistent with DAT output rounding. Density is in bohr^-3; kinetic density and stress are in Ha/bohr³; eigenvectors are dimensionless.

## Kinetic partition

Let t be the usual Laplacian-form kinetic-energy density. The four DM partition contributions sum to t with maximum residual 1.70e-10 Ha/bohr³. The three radial-orbital contributions sum to t with maximum residual 1.60e-10 Ha/bohr³. Maximum absolute t is 0.822037773 Ha/bohr³.

Both cancellation indicators have 293 finite values and 731 NaNs (undefined zero denominator). Finite ranges: eta_group 0.3008043677–1, eta_pair 0.29040721487–1. These are basis-dependent diagnostics.

## Visualization

![Actual integrated H direct-plane fields](../examples/atomic/figures/H_NM_FLPQ_32.png)

Produced with the supplied plotting helper from the actual DAT output, not the separate archived 512² atomic database. Coarse grid is intentional. The archived H and Na high-resolution figures remain unchanged.

## Scope

This is a minimal integrated execution check of the production paths with an H nonmagnetic fixed DM, not a proof for arbitrary material, spin mode, plane geometry, grid convergence or performance scaling. Historical development results remain separate. No new tests are required solely for packaging.

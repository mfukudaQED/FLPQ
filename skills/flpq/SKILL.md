---
name: flpq
description: Calculate local physical quantities from exported OpenMX density matrices with FLPQ. Use all supported input keywords, PAO interpolation modes, volume and direct plane grids, output selection, HDF5 conversion, and atomic examples.
---

# FLPQ usage and complete input reference

Use a compatible OpenMX SCF with DM.export On. Run in a fresh working directory containing OpenMX_LPQ.bin, OpenMX_LPQ_DM/ and an input file. The binary reads these from its current directory, not from the input-file path. Build from source/ with the local MPI/OpenMP, compiler and LAPACK/MKL settings; make HDF5=0 (default) or make HDF5=1 for optional HDF5. Clean rebuild when changing HDF5 mode. LEAK_DETECT=1 is an optional developer build, not needed for normal work. Do not submit a job without approval. Use local site instructions for MPI launch.

```bash
cd /path/to/calculation
mpiexec -n 4 /path/to/FLPQ/source/flpq flpq.inp
```

The optional single positional input argument defaults to flpq.inp. No additional binary CLI flags are supported.

## Density matrix selection

| Input | Default | Meaning |
|---|---|---|
| Num_DM_orb | 0 | Positive exported orbital index; requires Num_DM_spin |
| Num_DM_spin | -1 | Explicit spin index for orbital-resolved DM; choose from available exported spin blocks |
| Num_DM_k | 0 | Positive exported k index; use together with positive Num_DM_orb |
| DMmu_range | off | Read exported orbital-range sum DMmu_spin files; takes precedence over individual selection |

Use the full DM by leaving all defaults. Orbital and orbital+k selections require corresponding files named OpenMX_LPQ_DM_spin_XXXXXXXX.bin or OpenMX_LPQ_DM_spin_KKKKKKKK_XXXXXXXX.bin (eight-digit indices); k-only is rejected by the current reader. A range export reads OpenMX_LPQ_DMmu_spin.bin. Noncollinear imaginary blocks require their corresponding exports. Never invent indices or substitute incompatible files. DMmu_range on is for matching pre-exported range-summed files, not an input energy interval.

## PAO evaluation

| Input | Default | Values and purpose |
|---|---|---|
| PAO.Radial.Method | Legacy | Legacy, Spline |
| PAO.Angular.Method | Spherical | Spherical, Cartesian |
| PAO.Radial.Margin | 0.1 | Nonnegative real; legacy cutoff margin; ignored in Spline |
| PAO.Spline.Directory | ./PAO_Spline | Coefficient directory relative to cwd or absolute |

Omission retains the legacy/Spherical behavior, including the historical contracted-PAO cutoff path; explicit new choices may differ. New evaluator supports s-f. Cartesian differentiates regular solid harmonics analytically, avoiding angular singular factors. Generate Spline tables with the companion OpenMX-PAO-Resampler M8-L script, using the original PAO actually used by the SCF and primitive radial multiplicities. Match species numbering, anchor values, grid length and cutoff. Do not disable anchor checks.

```bash
python3 /path/to/OpenMX-PAO-Resampler/tools/flpq-pao-m8l.py /path/to/Na9.0.pao --basis s3p2d1 --species 0 --output-dir ./PAO_Spline --margin 0.10
```

```text
PAO.Radial.Method Spline
PAO.Angular.Method Cartesian
PAO.Spline.Directory ./PAO_Spline
```

M8-L does not conserve integrated quantities by construction; 0.10 is not a universal optimal margin. If SCF used resampled PAOs, generate matching anchors rather than using tables prepared for original PAOs. For the archived atomic recipe, use the matching-spline helper in examples/atomic; it is an example tool, not a replacement for the ordinary M8-L CLI.

## Grid settings

| Input | Default | Values |
|---|---|---|
| Grid.Mode | Volume | Volume, Plane |
| Dens_Ngrid | 0 0 0 | Three integer grid counts; zero defaults to OpenMX grid in Volume. Plane requires Nu Nv 1, Nu,Nv>=2 |
| dens_origin.unit | Ang | Ang, AU; Fractional in Plane only |
| dens_origin | 1e9 1e9 1e9 sentinel | Origin; omit in Volume for imported origin |
| Grid_vectors.Unit | Ang | Ang, AU; Fractional in Plane only |
| &lt;Grid_vectors ... Grid_vectors&gt; | imported lattice | Three vectors, one per line |
| save_memory_3d | off | on/off; volume slice-based memory saving only |

### Volume example

```text
Grid.Mode Volume
Dens_Ngrid 64 64 64
Output.Quantities basic,rcp
Output.Format legacy
```

### Plane mode

All methods require Dens_Ngrid Nu Nv 1, save_memory_3d off, Output.Format legacy. Plane evaluates full 3D derivatives at 2D sample points; no 3D interpolation. Periodic image list must fit the stored OpenMX CpyCell range. Solver 4 (transport), HDF5 and low-memory volume slicing are unsupported in Plane.

| Input | Default | Meaning |
|---|---|---|
| Plane.Method | Vectors | Vectors, ThreePoints, Normal, Miller |
| Plane.Unit | Ang | Ang, AU, Fractional; default coordinate unit for plane |
| Plane.Points block | required for ThreePoints | Three noncollinear points A,B,C; spans B-A and C-A |
| Plane.Center | required for Normal/Miller | Center position in Plane.Unit |
| Plane.Normal | required for Normal | Cartesian dimensionless nonzero direction |
| Plane.Miller | required for Miller | Three integer indices, not all zero; original SCF reciprocal lattice |
| Plane.Size | required for Normal/Miller | Two positive physical lengths |
| Plane.Size.Unit | AU if Plane.Unit=AU, otherwise Ang | Ang, AU (never Fractional) |
| Plane.Rotation | 0 | Right-hand rotation about normal in degrees (Normal/Miller) |

Vectors: explicitly give dens_origin and three Grid_vectors; third vector is nonzero and out of plane. For ThreePoints/Normal/Miller do not provide dens_origin or Grid_vectors.

```text
Grid.Mode Plane
Plane.Method Vectors
Plane.Unit AU
Dens_Ngrid 512 512 1
dens_origin -6 -6 0
<Grid_vectors
12 0 0
0 12 0
0 0 1
Grid_vectors>
save_memory_3d off
Output.Format legacy
```

```text
Grid.Mode Plane
Plane.Method ThreePoints
Plane.Unit Fractional
Dens_Ngrid 512 512 1
<Plane.Points
0 0 0
1 1 0
0 0 1
Plane.Points>
save_memory_3d off
Output.Format legacy
```

```text
Grid.Mode Plane
Plane.Method Normal
Plane.Unit Fractional
Plane.Center 0.5 0.5 0.5
Plane.Normal 0 0 1
Plane.Size.Unit AU
Plane.Size 12 12
Plane.Rotation 0
Dens_Ngrid 512 512 1
save_memory_3d off
Output.Format legacy
```

```text
Grid.Mode Plane
Plane.Method Miller
Plane.Unit Fractional
Plane.Center 0.5 0.5 0.5
Plane.Miller 1 1 0
Plane.Size.Unit Ang
Plane.Size 8 8
Plane.Rotation 30
Dens_Ngrid 512 512 1
save_memory_3d off
Output.Format legacy
```

The sampled grid excludes terminal endpoints. Use noncollinear physical vectors for oblique cells. Never treat a 2D slice as a 3D integral.

## Output options

| Input | Default | Values |
|---|---|---|
| Output.Quantities | all | See quantity list below |
| Output.Stress.Decomposition | off | on/off; historical all additionally includes full, symmetric and antisymmetric stress when on |
| Output.Kinetic.Decomposition | off | on/off; experimental, see below |
| Output.Format | legacy | legacy, hdf5, both; Plane legacy only |
| Output.HDF5.Precision | float64 | float64, float32 |
| Output.HDF5.Compression | gzip | gzip, none |
| Output.HDF5.GzipLevel | 4 | 0..9 |
| Output.HDF5.OnExisting | error | error, replace; per-field atomic replacement |
| Output.HDF5.ChunkY | 16 | 1..128, bounded by grid size |
| Output.HDF5.ChunkZ | 128 | 1..512, bounded by grid size |
| Output.HDF5.BlockPoints | 512 | 16..8192 |
| Output.HDF5.LogPerformance | off | on/off |

HDF5 requires HDF5=1 at build. Do not overwrite existing data; choose a fresh cwd. Partial files are not silently removed; OnExisting applies to HDF5, not legacy output.

### All 14 output quantities

| Type | Names |
|---|---|
| Scalar | electron_density, kinetic_energy_density, energy_density_tau, chemical_potential, zeta_potential (NC only) |
| Vector | charge_current, kinetic_momentum, spin_vorticity, spin_angular_momentum, zeta_force (NC only) |
| Tensor | stress_diag, stress, stress_S, stress_A |

Presets: all (standalone, historical spin-dependent set), all_scalar, all_vector, all_tensor, basic (electron_density, spin_angular_momentum, zeta_potential when NC), rcp (kinetic_energy_density, chemical_potential). Combine presets and explicit names using commas/spaces; no duplicate explicit names. Presets skip NC-only members when not NC. Explicit NC-only requests in other modes fail. all_tensor includes stress/S/A regardless of the decomposition flag. stress_diag contains three eigenvalues and nine eigenvector components, not the raw nine-element tensor. See ../../docs/OUTPUT_QUANTITIES.md.

```text
Output.Quantities electron_density,kinetic_energy_density,stress,stress_diag
```

### Experimental kinetic decomposition

Output.Kinetic.Decomposition on adds independent diagnostic DAT fields: kinetic_dm_self, kinetic_dm_intra_atom, kinetic_dm_intra_cell, kinetic_dm_inter_cell; kinetic_orb_lL_nN (zero-based l, one-based radial multiplicity); kinetic_abs_pair_sum; kinetic_eta_group; kinetic_eta_pair. These are not names for Output.Quantities. Restricted to single species, nonmagnetic, primitive basis, non-transport, Plane, legacy, save_memory_3d off. NaN denotes undefined zero denominator. These partitions depend on the basis/cell convention. Leave off for ordinary calculations.

## Optional HDF5 converter: all subcommands and flags

Install tools/requirements-hdf5.txt. Each command has -h/--help.

| Subcommand | Arguments |
|---|---|
| inspect | INPUT |
| cube | INPUT --output FILE [--overwrite] [--digits 14] [--component x/y/z/xx/.../zz OR --eigenvalue 1/2/3] |
| fieldcube | INPUT --output FILE [--overwrite] [--digits 14] |
| dat | INPUT --output FILE [--overwrite] [--digits 14] [--legacy-format] |

--digits accepts 3..17; --overwrite is off by default; --legacy-format uses fixed-width legacy formatting. Use --component for vector/tensor scalar selection, --eigenvalue for stress_diag; use metadata to select component. FieldCube does not support stress_diag.

```bash
python3 tools/flpq_convert.py inspect LPQ.stress_diag.h5
python3 tools/flpq_convert.py cube LPQ.stress_diag.h5 --eigenvalue 3 --output largest.cube
python3 tools/flpq_convert.py dat LPQ.kinetic_energy_density.h5 --output kinetic.dat
```

## Atomic examples

See ../../examples/atomic/README.md for H and Na SCF inputs, direct plane inputs, actual archived-data figures and plotting instructions. The supplied reference plots were generated from the separate atomic evaluator using previously completed OpenMX SCF data, not a new integrated FLPQ run. The Laplacian-form kinetic energy density can be negative; do not replace it with the positive gradient-norm density. Stress largest means the algebraically largest eigenvalue of the symmetric tensor, not the largest absolute value. Keep units, sign, field definition and provenance explicit.

### Example-helper CLI options

prepare_resampled_spline.py accepts required --resampler-root, --original, --resampled, --basis, --output-dir; optional --species 0, --margin 0.10, --intervals 120, --smooth 1e-14, -h/--help. The fit parameters must match the resampling run; the helper reuses the continuous original polynomial and anchors to the new PAO.

plot_atomic_fields.py accepts INPUT (atomic database HDF5 file or FLPQ LPQ directory), --format atomic-hdf5/flpq-dat (atomic-hdf5), --element (required), --plane xy/yz/zx (xy), --subtitle (automatic input-specific label if omitted), --output (required .png or .svg), -h/--help. The flpq-dat mode requires a single atom, square axis-aligned direct plane with equal centered coordinate axes, header.cube and both kinetic_energy_density/stress_diag DAT files. See the atomic README. The archived HDF5 is not the ordinary FLPQ per-quantity schema.

## Legacy optional utility

`python3 tools/data_LPQ.py HEADER_CUBE FIRST_DAT SECOND_DAT` uses three positional filenames and writes data.frmsf in the current directory, overwriting an existing file. It uses the first scalar column of each matching grid. This historical script has no supported options or help parser; use a fresh directory. It is not required for normal FLPQ or HDF5 conversion.

## Release validation status

The release code passed C syntax checks, selector tests, the HDF5=0 development link (-O0), and the optimized Intel MPI/ICC/MKL HDF5=1 build with all shared-library dependencies resolved. Independent H PAO resampling and matching-spline preparation passed. The integrated H fixed-DM test completed on four MPI ranks: 32³ volume and 32² direct plane agree to DAT precision for all common fields; HDF5/DAT and decomposition residuals are within the recorded output rounding. Actual FLPQ DAT plotting succeeded. See ../../docs/VALIDATION_V030.md for scope and numbers. Do not extrapolate this single nonmagnetic atomic test to every material, spin mode or plane geometry.

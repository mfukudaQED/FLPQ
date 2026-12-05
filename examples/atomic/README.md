# Atomic examples: kinetic energy density and electronic stress

The examples use neutral nonmagnetic H and Na (valence electron counts 1 and 9), GGA-PBE, 300 Ry, 300 K, no SOC, OpenMX DFT_DATA19 Standard basis H6.0-s2p1 / Na9.0-s3p2d1, M8-L reconstructed PAOs (margin 0.10, mesh factor 4).

## Archived scientific reference figures

![H kinetic energy density and largest stress eigenvalue](figures/H_NM_fields.png)

![Na kinetic energy density and largest stress eigenvalue](figures/Na_NM_fields.png)

[H SVG](figures/H_NM_fields.svg) · [Na SVG](figures/Na_NM_fields.svg)

These are saved 512 x 512 xy fields from the existing atomic database (Job 14503, December 2026), evaluated by the separate isolated-atom M8-L evaluator on completed OpenMX SCF density matrices, not new integrated FLPQ runs. No SCF or field evaluation was repeated to make these figures. Raw PAO/VPS, SCF binary, DM and HDF5 data are not included.

Coordinates are relative to the nucleus in bohr. Fields use Ha/bohr^3. Blue is negative, red positive and white zero; each colorbar uses an independent symmetric asinh scale (s=10^-4 times the maximum absolute field). No numerical clipping; color intensities across different panels are not directly comparable.

| Atom | t min | t max | Largest stress min | Largest stress max |
|---|---:|---:|---:|---:|
| H | -2.023439e-4 | 8.220378e-1 | -2.740126e-1 | 1.661983e-2 |
| Na | -2.613516e-2 | 3.326483e+1 | -2.086975e+1 | 2.045380e-1 |

For real nonrelativistic orbitals with spin-summed DM D,

```math
t(\mathbf r)=-\frac12\sum_{ij}D_{ij}\phi_i(\mathbf r)\nabla^2\phi_j(\mathbf r).
```

```math
\tau_{kl}(\mathbf r)=\frac12\sum_{ij}D_{ij}
\left[\phi_i\partial_k\partial_l\phi_j-(\partial_k\phi_i)(\partial_l\phi_j)\right].
```

The largest stress eigenvalue is the algebraically largest eigenvalue of the symmetric tensor, not the largest absolute value. The Laplacian-form kinetic energy density can be negative, unlike the gradient-norm form. The saved radial-envelope analysis gives H outer electronic interface radius 1.99578 bohr, Na outer 5.11069 bohr and inner 1.00501 bohr. These are radial-envelope estimates, not a general topology analysis.

## Run FLPQ on a new atomic SCF

Use a fresh directory for each atom. Set FLPQ_ROOT, RESAMPLER_ROOT and DFT_DATA19 to the absolute paths of both source checkouts and the original OpenMX data. Supply the PAO/VPS files yourself.

```bash
# H example in a fresh directory.
cp "$FLPQ_ROOT/examples/atomic/H.dat" atom.dat
cp "$FLPQ_ROOT/examples/atomic/H.flpq.inp" flpq.inp
python3 "$RESAMPLER_ROOT/tools/flpq-pao-resample.py" \
  --input "$DFT_DATA19/PAO/H6.0.pao" --output-dir ./DATA/PAO \
  --margin 0.10 --mesh-factor 4
mkdir DATA/VPS
cp "$DFT_DATA19/VPS/H_PBE19.vps" DATA/VPS/
python3 "$FLPQ_ROOT/examples/atomic/prepare_resampled_spline.py" \
  --resampler-root "$RESAMPLER_ROOT" --original "$DFT_DATA19/PAO/H6.0.pao" \
  --resampled ./DATA/PAO/H6.0.pao --basis s2p1 --species 0 --output-dir ./PAO_Spline
# Example MPI invocation; follow the local scheduler and launch rules.
mpiexec -n 4 /path/to/openmx atom.dat -nt 1 > scf.log
# Check convergence and the OpenMX_LPQ.bin / OpenMX_LPQ_DM export.
mpiexec -n 4 "$FLPQ_ROOT/source/flpq" flpq.inp > flpq.log
```

For Na, use Na.dat, Na.flpq.inp, Na9.0.pao, Na_PBE19.vps and s3p2d1. The example helper preserves the original continuous polynomial and anchors it to the resampled PAO used in SCF, using the archived method. Do not fit the resampled PAO twice. The H fixed-DM integrated test succeeded on a smaller 32² direct plane; the 512² example and new Na SCF workflow were not rerun.

For fixed-DM analysis of an SCF using original PAOs, skip resampling and use flpq-pao-m8l.py directly with the original PAOs and species.

## Visualization and outputs

Plane mode writes legacy DAT. Plot LPQ.kinetic_energy_density.dat as a signed scalar. LPQ.stress_diag.dat contains three eigenvalues and associated eigenvectors; select the algebraically largest eigenvalue. Subtract the atomic position from the output coordinates to center the atom. For volume fields, HDF5 and the converter are also available. See [quantity reference](../../docs/OUTPUT_QUANTITIES.md).

To redraw the reference figures from an existing atomic database HDF5 (not FLPQ per-quantity HDF5):

```bash
python3 -m pip install -r "$FLPQ_ROOT/examples/atomic/requirements-plot.txt"
python3 "$FLPQ_ROOT/examples/atomic/plot_atomic_fields.py" /path/to/H/NM.h5 \
  --element H --plane xy --subtitle "M8-L | GGA-PBE | 300 Ry | 300 K | NM | SOC off" \
  --output H_fields.png
```

To plot the actual FLPQ atomic example output after the calculation, run:

```bash
python3 "$FLPQ_ROOT/examples/atomic/plot_atomic_fields.py" ./LPQ \
  --format flpq-dat --element H --plane xy --output H_flpq_fields.png
```

This reads header.cube and the two DAT files. The first three stress_diag values after coordinates are eigenvalues, so the maximum is taken without relying on eigenvalue ordering. The helper supports a single atom, a square axis-aligned direct plane with equal centered coordinate axes, and no interpolation. The parser and plotting were checked on a synthetic format-only fixture and successfully applied to the actual H fixed-DM direct-plane output.

![Actual FLPQ 32 x 32 H direct plane](figures/H_NM_FLPQ_32.png)

This figure uses the integrated FLPQ optimized HDF5-enabled executable (although Plane writes DAT), 4 MPI ranks, existing H DM, M8-L/Cartesian, and a 20 bohr square. The grid spacing is 0.625 bohr; coarse pixels are intentional. The archived 512² references above use a different evaluator and sampling range. This is not a grid-convergence test. See [Validation](../../docs/VALIDATION_V030.md).

Plotting options: positional INPUT (atomic HDF5 or LPQ directory), --format atomic-hdf5/flpq-dat (default atomic-hdf5), required --element, --plane xy/yz/zx (default xy), --subtitle (automatic format-specific default), required --output (.png/.svg), -h/--help. Matching-spline example options: --resampler-root, --original, --resampled, --basis, --output-dir (all required), --species (0), --margin (0.10), --intervals (120), --smooth (1e-14), -h/--help. Use exactly the same reconstruction parameters as the resampling run.

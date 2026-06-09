# Constant Stress Thin Film Frank-Read Source Experiment

This experiment is a non-FEM ParaDiS run for a thin FCC film with a centered
array of Frank-Read sources.  A constant applied shear stress is used so the
sources bow out and multiply dislocation content, and surface stress is written
periodically by cycle.

## Geometry

- Film dimensions: `200 b x 200 b x 20 b` in the local film coordinates.
- Source layout: `4 x 4` Frank-Read sources centered on local
  `x,y = {-60, -20, 20, 60} b`.
- Source length: `30 b`.
- Source construction: pinned endpoint, mobile midpoint, pinned endpoint.
- Source line direction: local `Y = [1 1 -2] / sqrt(6)`.
- Slip plane: local `z = 0`, parallel to the film surfaces.
- Film normal / slip plane normal: crystal `[111]`.
- Burgers vector: `[1/sqrt(2), -1/sqrt(2), 0]`, an FCC `<110>`
  direction lying in the `(111)` plane.

## Loading

- Constant stress: `loadType = 0`.
- Applied stress is the symmetric tensor `tau * (b tensor n + n tensor b)`
  with `tau = 2.0e9 Pa`, `b = [1 -1 0] / sqrt(2)`, and
  `n = [111] / sqrt(3)`.
- In ParaDiS Voigt order this is:
  `s_xx = 1.632993161855e9`, `s_yy = -1.632993161855e9`,
  `s_zz = 0`, `s_yz = -8.164965809277e8`,
  `s_zx = 8.164965809277e8`, `s_xy = 0`.

## Surface Stress Output

Surface stress uses the existing ParaDiS `GetFieldPointStress()` routine.  It
does not use FEM.

- Output trigger: every `100` cycles.
- Output directory: `OUTPUT_thin_film_fr_sources/surface_stress/`.
- File names: `surface_stress_cycle_100.dat`, `surface_stress_cycle_200.dat`,
  etc.
- Surface grid: `41 x 41` on the large top/bottom faces, with sparse sampling
  through thickness on the side faces.

## Run

From WSL or a login node:

```bash
cd paradis
bash experiments/constant_stress_thin_film_loop/run_wsl.sh
```

On Slurm:

```bash
sbatch experiments/constant_stress_thin_film_loop/submit_thin_film_loop.slurm
```

# Constant Loading Surface Stress Experiment

This experiment starts from a single square dislocation loop, applies a
constant strain-rate loading condition, uses periodic boundaries as the
infinite-medium approximation, and writes analytic dislocation stress on the
six box faces every 0.01 axial strain. It does not use FEM.

## Files

- `surface_stress_constant_loading.ctrl`: ParaDiS control file.
- `surface_stress_constant_loading.data`: Initial dislocation configuration.
- `run_wsl.sh`: Convenience runner from WSL.

## Design

- Initial dislocation: closed square loop centered at the origin.
- Burgers vector: `[1, 0, 0]`.
- Slip plane normal: `[0, 0, 1]`.
- Constant loading: `loadType = 1`.
- Loading direction: `edotdir = [0, 0, 1]`.
- Infinite boundary approximation: `BoundaryType = 0` (`PERIODIC_BOUNDARY`).
- FEM coupling: `EnableFEM = 0`.
- Surface-stress output interval: `surfaceStressStrainInterval = 0.01`.
- Surface-stress sampling: `21 x 21` points on each of the six box faces.
- Surface-stress files: `surface_stress/surface_stress_<strain*10>.dat`.

With the provided `eRate = 1.0`, the first stress file is written at strain
0.01 as `surface_stress_0.1.dat`, the second at strain 0.02 as
`surface_stress_0.2.dat`, etc.

## Run

From WSL:

```bash
cd "/mnt/c/Users/jingl/OneDrive - Johns Hopkins/Researches/paradis-void_original/paradis"
bash experiments/constant_loading_surface_stress/run_wsl.sh
```

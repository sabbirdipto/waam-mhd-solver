# MHD Simulation of Wire-Arc Additive Manufacturing

This repository contains an OpenFOAM solver and the simulation cases for the melt pool in gas metal arc (GMAW) wire-arc additive manufacturing, with and without an applied magnetic field.

**Transverse field:** IN625 without a field (left) and with -15 mT along y (right). The field pushes the melt backward, opposite to the travel direction.

<p align="center">
  <img src="melt_pool_transverse_field.gif" alt="IN625 melt pool without a field and with -15 mT along y" width="900"/>
</p>

**Axial field:** H13 steel without a field (left) and with +50 mT along z (right). The field makes the melt swirl around the arc.

<p align="center">
  <img src="melt_pool_axial_field.gif" alt="H13 melt pool without a field and with +50 mT along z" width="900"/>
</p>

Each animation shows the flow speed on the melt surface from above, and the temperature along the centre line. The black line is the liquidus, the grey line is the solidus and the red cross is the arc.

## Repository structure

```text
waam-mhd-solver/
├── solver/               laserbeamFoam, extended for arc welding
├── libraries/            magnetohydrodynamics and heat source libraries
├── materials/            metal and gas properties, one folder per material
├── meshes/               mesh and gravity direction, one folder per plate
├── settings/             numerical settings and starting fields shared by all cases
├── cases/                only what is specific to each case
├── post_tools/           plotting code
├── caseMatrix.csv        list of all cases and their conditions
├── Allwmake              builds the libraries and the solver
├── run_case.sh           assembles and runs one case
└── run_postprocess.py    makes the figures
```

## Model

The solver tracks the metal and the gas with a volume-of-fluid method and solves for flow, temperature, melting and solidification. For arc welding it adds:

- **Arc heat:** a Gaussian heat flux on the metal surface that moves with the torch. The heat carried by the droplets is subtracted from the arc power.
- **Droplets:** molten wire is added as spheres under the torch, at the wire feed rate of the case. Their impact is applied as a pressure.
- **Arc pressure and surface tension,** including the flow driven by surface tension differences (Marangoni flow).
- **Welding current:** the current through the bead and the plate is solved from an electric potential. It gives the Lorentz force and the Joule heating.
- **Magnetic field:** the field of the current itself plus a uniform applied field, `B_applied_T` in `caseParameters`.
- **Second metal:** the plate can have different properties from the wire.

## Requirements

- OpenFOAM v2506 (openfoam.com) with MPI
- Python 3.9 or later with NumPy, Matplotlib and Pillow, for the figures

## Build

```bash
source /usr/lib/openfoam/openfoam2506/etc/bashrc
./Allwmake
```

Change the first path if OpenFOAM is installed somewhere else.

## Run a case

```bash
./run_case.sh IN625-B0
```

The script combines `settings/`, the material, the mesh and the case folder into `runs/IN625-B0/`, then meshes, decomposes, solves and reconstructs. Files in the case folder replace shared files with the same name. Run it without a name to list the cases. To assemble a case without running it:

```bash
./run_case.sh --setup-only IN625-B0
```

Each case uses 6 processes. On a 6-core desktop, 0.1 s of welding takes roughly 1.5 hours.

Cases ending in `-cool` continue a finished case for 1 s with the arc off, so that the bead solidifies. Run the case named in the `parent` column of `caseMatrix.csv` first.

## Make the figures

```bash
python run_postprocess.py IN625-B0
python run_postprocess.py IN625-B0 IN625-Bym15 --plot melt-pool --time 2
```

With two cases, the results are drawn for comparison. `--plot` selects `melt-pool`, `bead` or `animation`. The bead plot shows height, width, cross-section and fused depth along the bead, and saves the values as CSV. Figures are saved in `figures/`.

## Cases

| Case | Wire / plate | Applied field | Purpose |
|---|---|---|---|
| `H13-prod` | H13 / H13 | none | Bead at 200 A, 22 V, 8.3 mm/s. Earlier model: the current follows a fixed formula for a flat plate instead of being solved |
| `H13-B0` | H13 / H13 | none | Same welding conditions with the current solved; reference for `H13-Bz50` |
| `H13-Bz50` | H13 / H13 | +50 mT along z | Effect of an axial field |
| `IN625-B0` | IN625 / IN625 | none | Bead at 140 A, 18 V, 5.8 mm/s; reference for `IN625-Bym15` |
| `IN625-Bym15` | IN625 / IN625 | -15 mT along y | Effect of a transverse field that pushes the melt backward |
| `IN625-S235-B19.3` | IN625 / S235 steel | none | Bead at 157 A, 23.5 V, 5.25 mm/s, for comparison with an experiment |
| `IN625-S235-B19.3-cavity` | IN625 / S235 steel | none | Same bead, with part of the droplet heat released inside the melt pool |

The torch moves along +x, y points across the bead and z points up. All conditions are in `caseMatrix.csv`.

**Note on the H13 pair:** `H13-B0` and `H13-Bz50` use an earlier version of the current model (`current_surface_fix` is false), which underestimates the magnetic force by about a quarter. The IN625 cases use the corrected version. Compare field effects only between cases with the same setting.

## Add a case

1. Create `cases/<name>/constant/caseParameters` and `cases/<name>/system/controlDict`, starting from a similar case.
2. Add a row to `caseMatrix.csv` with its material and mesh.
3. For a new metal or plate, add a folder to `materials/` or `meshes/`.

## License

The solver is based on [laserbeamFoam](https://github.com/laserbeamFoam/LaserbeamFoam) and OpenFOAM, and is distributed under the GNU General Public License v3. See `LICENSE`.

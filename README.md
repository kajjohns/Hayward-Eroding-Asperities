[![DOI](https://zenodo.org/badge/1307844462.svg)](https://doi.org/10.5281/zenodo.21477115)

# Hayward Fault Eroding-Asperity Model

MATLAB code for the eroding-asperity simulations described in the submitted
manuscript **“Decadal Creep Acceleration and Asperity Erosion on the Hayward
Fault”** by Shirzaei et al.

The model represents the Hayward Fault as a rectangular strike-slip fault with
four initially locked asperities. Following an earthquake, the asperities shrink
according to the crack-propagation rule of Cattania and Segall (2019), and the
code calculates the resulting interseismic slip and creep-rate evolution.

## Workflow

The complete workflow is:

1. `setup_fault_geometry.m` — define the discretized fault and locate or build
   the hierarchical stress-interaction matrix.
2. `run_Hayward_propagation.m` — define the asperities, solve for coseismic slip,
   propagate their boundaries, calculate creep rates, and save the results.
3. `plot_creep_rates.m` — create overview plots, or
   `plot_manuscript_figs.m` — create the plots used in the manuscript analysis.

For the standard model, run the convenience script from MATLAB:

```matlab
run_all
```

The simulation writes `results/Hayward_propagation_results.mat`. Once that file
exists, either plotting script can be run in a fresh MATLAB session. Scripts may
be launched from any working directory.

## Requirements

- MATLAB (tested on R2024a)
- Signal Processing Toolbox (`sgolayfilt`)
- A platform-compatible HMMVP MEX binary

Precompiled HMMVP 0.16 binaries are included for 64-bit Intel Macs
(`mexmaci64`) and Apple Silicon Macs (`mexmaca64`). Users on Linux or Windows
must compile HMMVP using the instructions in `hmmvp0.16/readme.txt` and a
configured MATLAB C++ MEX compiler.

The full-resolution standard model uses 40,000 fault elements and can require
substantial memory and computation time.

## H-matrix data file

The standard precomputed file is
`Hmat_nhe400nve100hmat1rerr-2.00.dat` (approximately 398 MB). Because GitHub
does not accept regular Git objects larger than 100 MB, this file is intentionally
excluded by `.gitignore` and should be distributed as part of the associated
Zenodo record. Place it in the repository root before running the model.

SHA-256 checksum:

```text
86fad3156e43d75cbb249c25770fa8b8fd447f5ba3734a3cbb761d522e69cac1
```

Alternatively, edit `setup_fault_geometry.m` and set:

```matlab
build_hmatrix = true;
```

The H-matrix will be generated if it is missing. This calculation can be much
more expensive than subsequent model runs.

## Configuration

The documented user-editable blocks are at the top of the two main scripts:

- Fault dimensions, discretization, and H-matrix generation:
  `setup_fault_geometry.m`
- Asperity polygons, size factors, stress drops, fault slip rate, erosion scaling,
  H-matrix thread count, and output times: `run_Hayward_propagation.m`

If fault dimensions or discretization are changed, a matching H-matrix must be
generated. Its filename is derived automatically from `nhe`, `nve`, and the
H-matrix approximation tolerance.

## Repository contents

- `run_all.m` — one-command standard workflow
- `setup_fault_geometry.m` — fault geometry and H-matrix setup
- `run_Hayward_propagation.m` — eroding-asperity simulation
- `plot_creep_rates.m` — overview visualizations
- `plot_manuscript_figs.m` — manuscript-related visualizations
- `tools/` — geometry, Green's-function, solver, plotting, and input-data helpers
- `hmmvp0.16/` — HMMVP hierarchical-matrix software
- `slanCM/` — scientific colormaps used for visualization

## Reproducing the standard results

1. Clone or download this repository.
2. Download the precomputed H-matrix from the accompanying Zenodo record and
   place it in the repository root.
3. Start MATLAB and change to the repository directory (optional).
4. Run `run_all`.
5. Run `plot_creep_rates` or `plot_manuscript_figs`.

Progress is printed for each modeled time step. The final output MAT-file
contains the creep rates, cumulative slip, asperity masks, coseismic slip, fault
geometry, time vector, and principal model parameters.

## Third-party software and data

This repository includes HMMVP 0.16 by Andrew M. Bradley, distributed under the
Eclipse Public License 1.0; see `hmmvp0.16/readme.txt`. The `slanCM` colormap
utility and its data are also bundled. Before public release, the authors should
confirm and document the license and source/version for every bundled third-party
component and for `tools/AA_rates.xlsx`.

## Citation

If you use this code, please cite the accompanying paper and the archived Zenodo
release.

The HMMVP author requests citation of:

> A. M. Bradley, “HMMVP: Software to Compute Matrix-Vector Products with an
> H-Matrix,” 2012.

## License

The original Hayward Fault eroding-asperity model code is released under the
BSD 3-Clause License. See `LICENSE`. Bundled third-party software and data remain
subject to their respective terms; see `THIRD_PARTY_NOTICES.md`.

# Example data and IMAS replay

The [first checkpoint and plot](../../README.md#first-checkpoint-and-plot)
generates all inputs locally. The notebooks below use separately supplied
archives. Neither archive requires the private solver regression repository.

## Choose the files

| Archive | Contents under `hdg_postprocess/demos/data/` | Examples |
| --- | --- | --- |
| `hdg-imas.tar` (143,800,320 bytes) | `imas/`, including `replay/` and `reader/` | Cold start, five saved states, two reader notebooks |
| `hdg-legacy.tar` (519,485,440 bytes) | `solutions/`, `meshes/`, `reference_elements/`, `atomic/`, `pics/` | Three modern API and six compatibility notebooks |

Use the archive that serves your notebooks. Verify its SHA-256 before
extracting into a fresh checkout. From the solver root, with the archives
in the parent directory, run the commands for the archive you have.

```bash
mkdir -p hdg_postprocess/demos/data
echo '97bc34bbbfb7367e6f2f0e7bf934627e9f475dd73bc65dc9e238ca2eb68f4eb5  ../hdg-imas.tar' | sha256sum -c - &&
    tar -xf ../hdg-imas.tar -C hdg_postprocess/demos/data
```

```bash
mkdir -p hdg_postprocess/demos/data
echo '1b6eb6ea6376a3fbd2eb7aff5b6c2cc06f3dbddf7f0f1bd2bdda0aae174cd0fc  ../hdg-legacy.tar' | sha256sum -c - &&
    tar -xf ../hdg-legacy.tar -C hdg_postprocess/demos/data
```

## Run a short IMAS example

From `hdg_postprocess/`, install the notebook extras in the Python environment
used by your Jupyter kernel.

```bash
python -m pip install -e '.[imas,imas-input,imas-dashboard]' ipykernel
```

Follow the [IMAS guide](../../hdg_postprocess/demos/imas/README.md).
The cold start uses five files in `imas/` alone. These are `imas_demo.nc`,
`param.txt`, `mesh.msh`, `geometry.geo` and `transport_model.nml`.
Select a new run directory and a 2D thermal neutral executable. Set
`duration_s = 0.001` for a 1 ms check. **Run All** prepares the inputs.
Use **Start / retry** to launch the solver. Check that the solver accepted
a step beyond the initial state.

In the replay notebook, select the new run, choose a fresh netCDF path
and enable `export`. Reopen the result and compare the times in `summary`,
`equilibrium` and `plasma_profiles`. Check the final electron density plot
and the tagged wall. Keep the native HDF5 checkpoints for restart.

For Python-only replay, select `imas/replay/` with its five solution files,
driving histories, original settings, trace history and P8 reference element.
The reader notebooks use the three netCDF entries in `imas/reader/`.

## Interpret the historical examples

The modern API and compatibility notebooks analyse solutions from earlier
solver versions. They illustrate circular plasma and neutral calculations,
partitioned meshes, detached plasma, boundary fluxes, power balances and
transport profiles. Keep the corresponding external meshes, reference
elements and atomic coefficients with these solutions. For new calculations,
use the [current templates](configuration.md#choose-a-starting-configuration).

# Postprocessing notebooks and IMAS replay

Ask the SolEdge-HDG developers for **SolEdge-HDG-postprocessing-examples.zip**
matching your release. It contains the data for all 13 notebooks. The
[diverted plasma tutorial](../../examples/diverted/README.md) uses a separate ZIP.

## Install the notebook data

Save the ZIP beside the solver checkout. From the solver root, run

```bash
git submodule update --init -- hdg_postprocess
unzip ../SolEdge-HDG-postprocessing-examples.zip -d hdg_postprocess/demos/data
```

For a standalone **HDG_postprocess** checkout, save the ZIP beside it
and run this command from the postprocessor root instead.

```bash
unzip ../SolEdge-HDG-postprocessing-examples.zip -d demos/data
```

Check that `demos/data/` contains `README.txt` and six folders directly
inside it. The notebooks are in the neighbouring directories under `demos/`.

| Notebooks | Data under `demos/data/` |
| --- | --- |
| `modern_api/` and `compatibility/` | `solutions/`, `meshes/`, `reference_elements/`, `atomic/` and `pics/` |
| `imas/imas_cold_start.ipynb` | `imas/` with `imas_demo.nc`, `param.txt`, `mesh.msh`, `geometry.geo` and `transport_model.nml` |
| `imas/imas_replay.ipynb` | `imas/replay/` with five checkpoints, input histories, settings, scalar traces and the P8 reference element |
| `imas/imas_reader_basics.ipynb` and `imas/imas_reader_colormaps.ipynb` | Three netCDF entries in `imas/reader/` |

## Explore a saved solution

From the postprocessor root, run `python -m pip install . ipykernel` in
your Jupyter environment, or use the [IMAS extras](#run-a-short-imas-example)
to run all 13 notebooks.

Open `demos/modern_api/01_solution_basics.ipynb`. The three
modern API and six compatibility notebooks use results from earlier
solver versions to illustrate transport profiles, wall fluxes and power
balances. Keep the matching meshes and reference elements with these
solutions. For new calculations use the [current templates](configuration.md#choose-a-starting-configuration).

## Run a short IMAS example

From the postprocessor root, install the IMAS extras in the Python
environment you will select as your Jupyter kernel.

```bash
python -m pip install -e '.[imas,imas-input,imas-dashboard]' ipykernel
```

To explore the supplied run without a solver, open
`demos/imas/imas_replay.ipynb` and set `run_directory = sample_run`.

To simulate the first millisecond yourself, open
`demos/imas/imas_cold_start.ipynb`.

1. Set `duration_s = 0.001` and choose a new `run_directory`.
   An existing run reuses its saved inputs.
2. Set `solver_path` to the absolute path of your 2D thermal neutral
   executable. The supplied input selects [PETSc](../installation.md#mpi-with-petsc).
   For [PaStiX](../installation.md#serial-pastix), add
   `overrides["lssolv_lst"] = {"sollib": 1}` after the `overrides` definition.
3. Choose **Run All** to prepare the inputs, then **Start / retry**.
   Check that the solver accepts a step beyond the initial state.

In `imas_replay.ipynb`, select that run directory. Set `export_uri` to
a new `.nc` path and `export = True` to write the result. The notebook
reopens the entry. Compare the times in `summary`, `equilibrium` and
`plasma_profiles`, then check the final density plot and tagged wall.
Keep the native HDF5 checkpoints for restart.

The [IMAS guide](https://github.com/wave46/HDG_postprocess/blob/4100e6b15ef8e37262115a06b9fc4265ca658266/demos/imas/README.md)
in `demos/imas/README.md` covers wall selection, density feedback and live export.

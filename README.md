# SolEdge-HDG

SolEdge-HDG simulates the plasma and neutrals at the edge of a tokamak.
You can study how heating, cross-field transport, gas puffing and wall
recycling affect density, temperature and flow in the scrape-off layer
and divertor. The solver uses the hybridizable discontinuous Galerkin
method on a mesh fitted to the wall. With a time sequence of magnetic
equilibria, you can follow the edge plasma throughout a discharge, including
transitions between limited and diverted configurations.

![Electron temperature and adaptive P8 mesh during a 500 ms transition from diverted to limited plasma](docs/figures/evolving-equilibrium.gif)

*This 500 ms segment of a discharge uses a synthetic equilibrium and a
simplified wall. The dashed line marks the last closed flux surface.
Electron temperature uses the same logarithmic scale throughout.*
[Compare snapshots at 0, 250 and 500 ms](docs/figures/evolving-equilibrium.png)
or [run the full ramp](examples/diverted/README.md#3-move-the-equilibrium)
with `--to-limited`.

For a new equilibrium, the [simulation guide](docs/simulation/configuration.md)
describes how to establish a steady plasma and follow it as the magnetic
equilibrium evolves. To explore existing results, the
[postprocessing notebooks](docs/simulation/demo-data.md) include saved
solutions, wall fluxes, transport profiles and an IMAS replay.

Synthetic diagnostics using **cherab-west**, **cherab-soledgehdg** and
**TWINTOK** are available on request from the SolEdge-HDG developers.

## Building

The example below uses GNU Fortran, PaStiX and Python 3.12. Check the
[dependencies and library paths](docs/installation.md#dependencies)
before building. Separate instructions cover
[MPI with PETSc](docs/installation.md#mpi-with-petsc) and
[Pitagora DCGP](docs/installation.md#pitagora-dcgp).

Clone the solver and initialize the public postprocessor. The first
example generates its own inputs and needs no private data. If you are
using a release candidate, add `--branch <branch-or-tag>` to `git clone`.

```bash
git clone --single-branch https://github.com/wave46/MHDG.git
cd MHDG
git submodule update --init -- hdg_postprocess
python3.12 -m venv ../hdg-env
source ../hdg-env/bin/activate
python -m pip install ./hdg_postprocess
cd lib
source Make.inc/init_vars_libs.sh && make -j
cd ..
```

## First checkpoint and plot

This small 2D example takes one step in an analytic circular magnetic
field on a square domain. From the solver root, run

```bash
MPLBACKEND=Agg python unit_tests/check_circular_mesh.py \
  test/MHDG-NGammaTiTeNeutral-serial-2D serial --demo ../hdg-first
```

Open `../hdg-first/overview.png`. The panels show plasma and neutral
density, ion and electron temperature, parallel Mach number and the
poloidal mesh. The initial plasma is almost uniform. Check the colour
bar ranges before interpreting the small variations across the domain.

The numbered HDF5 checkpoint in the same directory contains the plasma
state and mesh used for the plot. Choose a new output directory if you
repeat the example.

## Example datasets

The circular example generates its own inputs. For the other examples,
ask the SolEdge-HDG developers for the ZIP you need. Extract its contents
directly into the corresponding data directory.

| Example | Destination from the solver root |
| --- | --- |
| [Diverted plasma](examples/diverted/README.md) | `examples/diverted/data/` |
| [Postprocessing and IMAS notebooks](docs/simulation/demo-data.md) | `hdg_postprocess/demos/data/` |

Save the ZIPs beside the solver checkout. After [initializing the public
postprocessor](#building), run either or both commands from the solver root.

```bash
unzip ../SolEdge-HDG-simulation-examples.zip -d examples/diverted/data
unzip ../SolEdge-HDG-postprocessing-examples.zip -d hdg_postprocess/demos/data
```

Each `data/` directory should contain a `README.txt` directly inside it.
If your archive manager creates an extra folder, move its contents up one level.

## Simulating a discharge

The [diverted plasma tutorial](examples/diverted/README.md) follows an
Ohmic plasma from startup to a moving equilibrium. The supplied steady
checkpoint lets you explore the transient directly. To change heating,
recycling or flux limits, see
[Changing the physics](examples/parameters.md).

For a 2D Ohmic discharge, prepare a [tagged mesh and wall geometry](docs/simulation/configuration.md#prepare-geometry-and-physical-inputs),
a [magnetic equilibrium](docs/inputs/equilibrium.md) and a copy of the
[startup parameters](test/param_initial.txt) called `param.txt`. Set the
puff rate and recycling fractions for your wall. The template starts
with zero puff.

Keep each discharge in a separate directory. From the solver root, copy
the serial executable to the directory containing your inputs.

```bash
cp test/MHDG-NGammaTiTeNeutral-serial-2D /path/to/discharge/
cd /path/to/discharge
mkdir -p res
./MHDG-NGammaTiTeNeutral-serial-2D mesh.msh
```

The startup uses high diffusion to smooth early gradients. Follow
[diffusion reduction and steady restart](docs/simulation/configuration.md#obtain-an-initial-plasma-and-reduce-diffusion)
before interpreting steady profiles. From a converged state you can
[scan the puff rate](docs/simulation/configuration.md#exploratory-steady-puff-scans)
or [advance a moving equilibrium](docs/simulation/configuration.md#advance-a-moving-equilibrium).

The [physics and numerical guides](docs/README.md) describe model
assumptions, units, convergence tests and the contents of saved solutions.

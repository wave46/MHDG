# SolEdge-HDG

SolEdge-HDG simulates plasma transport across the **full poloidal
cross-section of a tokamak**, from the magnetic axis through the
scrape-off layer to the divertor and first wall. It solves the reduced
Braginskii equations coupled to a fluid model of neutral particles.

The hybridizable discontinuous Galerkin (HDG) method uses a high-order
mesh fitted to the vessel wall. With a sequence of magnetic equilibria,
you can follow a discharge in realistic geometry and on experimental
time scales, from current ramp-up through the flat-top to ramp-down.

![Electron temperature and adaptive P8 mesh during a 500 ms transition from diverted to limited plasma](docs/figures/evolving-equilibrium.gif)

*This 500 ms segment of a discharge uses a synthetic equilibrium and a
simplified wall. The dashed line marks the last closed flux surface.
Electron temperature uses the same logarithmic scale throughout.*
[Compare snapshots at 0, 250 and 500 ms](docs/figures/evolving-equilibrium.png)
or [reproduce the transition from diverted to limited plasma](examples/diverted/README.md#3-move-the-equilibrium).

For a new equilibrium, the [simulation guide](docs/simulation/configuration.md)
describes how to establish a steady plasma and follow it as the magnetic
equilibrium evolves. To explore existing results, the
[postprocessing notebooks](docs/simulation/demo-data.md) include saved
solutions, wall fluxes, transport profiles and an IMAS replay.

Synthetic diagnostics using **cherab-west**, **cherab-soledgehdg** and
**TWINTOK** are available on request from the SolEdge-HDG developers.

## Research, collaboration and publication

We welcome scientific collaborations. If you're planning a study with
SolEdge-HDG, we encourage you to contact the development team early.
We can help you choose physical models, assess their limitations and
identify relevant validation cases.

**You must contact the SolEdge-HDG scientific team before publishing
any results obtained with the code, including in a preprint.**
The scientific contacts are
[Éric Serre](https://m2p2.fr/annuaire-304/eric-serre-164.htm),
[Ivan Kudashev](https://m2p2.fr/annuaire-304/non-permanent-2206/ivan-kudashev-60468.htm)
and [Marcello Capasso](https://www.m2p2.fr/annuaire-304/non-permanent-2206/marcello-capasso-60658.htm).

In your publication, acknowledge SolEdge-HDG and cite the
[papers and doctoral theses](#publications-and-doctoral-theses)
relevant to your study.

For general questions, use [GitHub Discussions](https://github.com/wave46/MHDG/discussions).
Report bugs and request features through [GitHub Issues](https://github.com/wave46/MHDG/issues).

## Building

The example below uses GNU Fortran, PaStiX and Python 3.12. Install the
[dependencies](docs/installation.md#dependencies) first, including
[Gmsh](docs/installation.md#gmsh) and [PaStiX with SCOTCH](docs/linear-solvers.md#pastix-with-scotch).
Separate instructions cover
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

## Publications and doctoral theses

### Numerical methods and transport models

- G. Giorgiani et al. (2018), [HDG discretization in realistic tokamak geometry](https://doi.org/10.1016/j.jcp.2018.07.028), *Journal of Computational Physics*.
- G. Giorgiani et al. (2018), [Meshes independent of the magnetic field](https://doi.org/10.1002/ctpp.201700172), *Contributions to Plasma Physics*.
- G. Piraccini et al. (2022), [Turbulent transport in the 2D HDG solver](https://doi.org/10.3390/fluids7020063), *Fluids*.
- G. Piraccini et al. (2022), [Spatial adaptivity in SOLEDGE3X-HDG](https://doi.org/10.1002/ctpp.202100185), *Contributions to Plasma Physics*.
- M. Capasso et al. (2025), [Adaptive mesh refinement for plasma transport across the full cross-section](https://doi.org/10.1002/nme.70107), *International Journal for Numerical Methods in Engineering*.

### WEST and ITER simulations

- M. Scotto d’Abusco et al. (2022), [A full WEST discharge with evolving magnetic equilibrium](https://doi.org/10.1088/1741-4326/ac47ad), *Nuclear Fusion*.
- I. Kudashev et al. (2024), [Variable perpendicular transport coefficients in WEST](https://doi.org/10.1109/TPS.2024.3384031), *IEEE Transactions on Plasma Science*.
- M. Scotto d’Abusco et al. (2024), [The limiter-to-divertor transition in ITER](https://doi.org/10.1016/j.nme.2024.101750), *Nuclear Materials and Energy*.
- I. Kudashev et al. (2026), [WEST limiter ramp-up simulations and comparison with measurements](https://doi.org/10.1088/1741-4326/ae7812), *Nuclear Fusion*.

### Doctoral theses at Aix-Marseille Université

- Manuel Scotto d’Abusco (2022), [Modélisation numérique du transport turbulent cœur-bord dans un tokamak en géométrie réaliste par une méthode numérique avancée](https://theses.fr/2022AIXM0173).
- Giacomo Piraccini (2023), [Towards HDG spatial adaptivity for resolving fluid transport equations for magnetic fusion in realistic tokamak configurations](https://theses.fr/2023AIXM0139).
- Ivan Kudashev (2024), [Advanced numerical modelling of transport in tokamak plasma and confrontation to experiments](https://theses.fr/2024AIXM0498).

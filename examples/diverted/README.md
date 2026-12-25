# A diverted Ohmic plasma

Start with a smooth wall and a stationary magnetic equilibrium. Relax the
plasma at high diffusion, reduce the diffusion, then calculate a steady
solution at 1 m²/s. From that solution you can follow a moving equilibrium
or study how a radial transport model changes the profiles.

**For a quick first look**, plot the supplied steady solution, then
[prepare the run directories](#prepare-a-calculation) and skip to
[moving the equilibrium](#3-move-the-equilibrium).
On a workstation with four MPI ranks and three threads per rank, the
calculation through the short transient took about 53 minutes. Starting
from the supplied steady state skips the two longest stages. The short
transient took about four minutes.

## Get the example

Ask the SolEdge-HDG developers for **SolEdge-HDG-simulation-examples.zip**
matching your release. Save it beside the solver checkout. Extract the
five files and `README.txt` directly into `examples/diverted/data/`.
Run these commands from the solver root in the Python environment from the
[first plot](../../README.md#first-checkpoint-and-plot).

```bash
python -m pip install f90nml
unzip ../SolEdge-HDG-simulation-examples.zip -d examples/diverted/data
```

| File in `examples/diverted/data/` | Purpose |
| --- | --- |
| `mesh.msh`, `geometry.geo` | Initial mesh and wall geometry for aligned P8 adaptation |
| `equilibrium.h5` | Fixed field for startup, steady state and transport |
| `equilibrium_series.h5` | Synthetic magnetic history starting at the diverted end |
| `steady.h5` | Optional converged solution at 1 m²/s |

To see the starting state for the moving equilibrium, run

```bash
python examples/diverted/plot.py examples/diverted/data/steady.h5 ../steady-plots
```

Open `../steady-plots/overview.png` to see the fields and mesh. Each plot
command expects a new output directory.

## Prepare a calculation

Each calculation has a complete, commented input file. The
[preparation script](../../tools/prepare_diverted_demo.py) copies it to
`param.txt` in a new run directory. For the transport restarts it also
copies the matching model to `transport_model.nml`.

| Calculation | Solver input | Transport model |
| --- | --- | --- |
| Startup and diffusion reduction | [param_initial.txt](param_initial.txt) | — |
| Steady state at 1 m²/s | [param_steady.txt](param_steady.txt) | — |
| First 40 ms | [param_moving.txt](param_moving.txt) | — |
| Full 500 ms with `--to-limited` | [param_moving_to_limited.txt](param_moving_to_limited.txt) | — |
| Transport restart 1 | [param_transport_1.txt](param_transport_1.txt) | [0.5 m²/s floor](transport_model_1.nml) |
| Transport restart 2 | [param_transport_2.txt](param_transport_2.txt) | [0.1 m²/s floor](transport_model_2.nml) |
| Transport restart 3 | [param_transport_3.txt](param_transport_3.txt) | [0.01 m²/s floor](transport_model_3.nml) |

[Build the MPI solver](../../docs/installation.md#mpi-with-petsc) and
source its environment in the shell where you will run it. From the
solver root, prepare a new directory beside the checkout.

```bash
export HDG_ROOT="$PWD"
python tools/prepare_diverted_demo.py ../diverted-run --steps 12 --transport &&
    cd ../diverted-run
```

This creates `initial/`, `steady/` and `moving/` with the inputs for each
stage. `--transport` adds three optional steady restarts. No solver runs
during preparation. Edit each stage's `param.txt` to change the physics
or the mesh settings in `ADAPT_LST`.

`--steps 12` sets `nts = 12` in `initial/param.txt` only. This is a total
budget across all diffusion stages. In a four-rank run, the 1.25 m²/s
stage converged on step 11. The number of steps can change with the
adapted mesh. Omit the option to keep the template's 1,000-step budget.

The commands below start in `diverted-run/`. They use four Open MPI
ranks with three threads each on a two-socket workstation. Adjust
[rank and thread placement](../../docs/installation.md#running-with-mpi)
to your allocation. Set the thread counts once in the same shell.

```bash
export OMP_NUM_THREADS=3 OMP_PLACES=cores OMP_PROC_BIND=close OMP_DYNAMIC=false
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
```

The solver reads `param.txt` from the current directory. Give it the
mesh as its first argument. For a restart, add the saved solution as
the second argument. Each example copies the executable into the stage
directory so you can run it there.

The puff supplies 4 × 10¹⁹ particles/s. The wall recycles ions and
reflects neutrals with unit coefficients. Both pump coefficients are
0.95. The cryopump speed is zero. Reassess the [particle balance](../../docs/models/wall-recycling.md)
before using the same puff in a different geometry.

**To skip startup and the steady solve**, copy the supplied solution into
`diverted-run/` and go to [step 3](#3-move-the-equilibrium) or
[step 4](#4-explore-reduced-transport).

```bash
cp "$HDG_ROOT/examples/diverted/data/steady.h5" steady.h5
```

## 1. Relax the plasma and reduce diffusion

```bash
cd initial
cp "$HDG_ROOT/test/MHDG-NGammaTiTeNeutral-parall-2D" .
mpirun -np 4 --map-by ppr:2:socket:PE=3 --bind-to core \
    ./MHDG-NGammaTiTeNeutral-parall-2D mesh.msh > solve.log 2>&1
grep -E 'Time residual|Reducing diffusion' solve.log
cd ..
```

The four plasma diffusivities start at 20 m²/s to smooth steep gradients.
The first pseudo-step is 1 s. The interval can double after two easy
comparisons. When the time residual falls below `5e-7`, the solver saves
the stage and tries to halve the diffusivities.

Look for **20 → 10 → 5 → 2.5 → 1.25 m²/s**. At 1.25 m²/s the
residual fell from 5.10 × 10⁻⁷ on step 10 to 3.62 × 10⁻⁷ on step 11.
Check the
[saved diffusivities](../../docs/simulation/configuration.md#obtain-an-initial-plasma-and-reduce-diffusion)
and the time residual before continuing. Use the completed file named
below even if the solver has begun the next stage at 0.625 m²/s.
Files with `_NR`, a step number or `_partial` are intermediate states.
If the completed file is missing, check `initial/solve.log`. If the step
budget ran out, prepare a fresh run with a larger `--steps` value.

## 2. Solve for steady state

Copy the converged stage to `steady/restart.h5` and start the steady solve.

```bash
cd steady
cp "$HDG_ROOT/test/MHDG-NGammaTiTeNeutral-parall-2D" .
cp ../initial/Sol2D_mesh_DPe0.125E+01_DPai0.314E+06_DPae0.105E+08.h5 restart.h5
mpirun -np 4 --map-by ppr:2:socket:PE=3 --bind-to core \
    ./MHDG-NGammaTiTeNeutral-parall-2D mesh.msh restart.h5 > solve.log 2>&1
tail -40 solve.log
cd ..
```

The steady solve reads the embedded mesh and sets density, momentum and
both energy diffusivities to 1 m²/s. The stopping criterion is the Newton
update (`tNR = 2e-4`). The solver also prints the residual before each
update. Check the particle and power balances and the divertor temperatures.
In the four-rank run, the strike-point electron temperatures fell from
about 65 eV to 7 eV. A small pseudo-time residual can still leave
appreciable changes for the steady solve.

Once converged, save a copy as `steady.h5` for the two continuations.

```bash
cp steady/Sol2D_mesh_DPe0.100E+01_DPai0.314E+06_DPae0.105E+08.h5 steady.h5
python "$HDG_ROOT/examples/diverted/plot.py" steady.h5 steady-plots
```

## 3. Move the equilibrium

Use either your own `steady.h5` or the supplied steady solution.

```bash
cd moving
cp "$HDG_ROOT/test/MHDG-NGammaTiTeNeutral-parall-2D" .
mpirun -np 4 --map-by ppr:2:socket:PE=3 --bind-to core \
    ./MHDG-NGammaTiTeNeutral-parall-2D mesh.msh ../steady.h5 > solve.log 2>&1
tail -30 solve.log
cd ..
```

The plasma advances forward in time at fixed puff with feedback off.
The short example follows the first 40 ms with two nominal 20 ms BDF1
steps. The X-point moves about 2 mm. Check the final time in the log
before plotting the second accepted step.

```bash
python "$HDG_ROOT/examples/diverted/plot.py" moving/Sol*_0002.h5 moving-plots
```

To follow the full transition from a diverted to a limited plasma,
prepare a separate directory from `diverted-run/`. Both transients start
from the same steady plasma.

```bash
python "$HDG_ROOT/tools/prepare_diverted_demo.py" ../long-ramp --to-limited &&
    cd ../long-ramp/moving
```

In the new `long-ramp/moving/` directory, run the full transient.

```bash
cp "$HDG_ROOT/test/MHDG-NGammaTiTeNeutral-parall-2D" .
cp ../../diverted-run/steady.h5 restart.h5
mpirun -np 4 --map-by ppr:2:socket:PE=3 --bind-to core \
    ./MHDG-NGammaTiTeNeutral-parall-2D mesh.msh restart.h5 > solve.log 2>&1
tail -30 solve.log
cd ../../diverted-run
```

The 26 synthetic frames run from the diverted end toward the limited end.
The original frame times are stored in `provenance/source_time`.
The solver starts with 100 ms intervals and can halve them on failure or
double them after two easy comparisons. In the four-rank run, it took 12
accepted steps of 25–100 ms and about 41 minutes. Check that the last
accepted time is 0.50 s and `magnetic/topology` is `limited`. A 100 ms
step spans five magnetic frames. Use shorter steps to resolve the
transition time.

## 4. Explore reduced transport

This optional continuation starts from the same **stationary** solution
as step 3. Run it from `diverted-run/`. The three directories prepared
with `--transport` each use a full steady solve. The three restarts took
about 14 minutes on the same workstation. They met the update tolerance
in 29, 30 and 35 Newton iterations at the respective floors.

| Directory | Core floor | SOL D | SOL ν | SOL χᵢ | SOL χₑ |
| --- | ---: | ---: | ---: | ---: | ---: |
| `transport-1` | 0.5 | 0.75 | 0.75 | 0.75 | 0.75 |
| `transport-2` | 0.1 | 0.5 | 0.5 | 0.5 | 0.5 |
| `transport-3` | 0.01 | 0.3 | 0.3 | ⅔ | ⅔ |

All coefficients are in m²/s. The **⅔ values for ions and electrons**
account for the way SolEdge-HDG conserves total energy.
The thermal energy density, $(3/2)nT$, gives a factor of
3/2 in the temperature-gradient term of the diffusive energy flux.
When comparing with SOLPS-ITER or SOLEDGE3X-EIRENE, check the
[heat-flux convention](../../docs/models/transport-1d.md#coordinates-and-normalization).
For $q_\perp = -n\chi\nabla_\perp T$, the final values of `diff_e` and
`diff_ee` correspond to $\chi = (3/2)\times(2/3) = 1$ m²/s for each species.

The [Bohm/gyro-Bohm model](../../docs/models/transport-1d.md)
acts in the core. The four floors bound the calculated diffusivities
before blending into the SOL background. The [geometric pinch](../../docs/models/transport-1d.md#pinch-models)
uses `pinch_model = 2` and `c_pinch = -1` for inward transport of particles
only.

To help the steady solves converge, the example sets
[`transport_1d_relaxation = 0.5`](../../docs/models/transport-1d.md#transport-1d-relaxation).
After the first update, averaging the previous and newly calculated
profiles damps oscillations in the transport coefficients. Newton damping
acts separately on the plasma state.

```bash
cd transport-1
cp "$HDG_ROOT/test/MHDG-NGammaTiTeNeutral-parall-2D" .
mpirun -np 4 --map-by ppr:2:socket:PE=3 --bind-to core \
    ./MHDG-NGammaTiTeNeutral-parall-2D mesh.msh ../steady.h5 > solve.log 2>&1
tail -40 solve.log
cd ..
```

After each solve check convergence, balance and the radial profiles before
lowering the floor. Plot the first result and use it to start the second.

```bash
cd transport-2
cp "$HDG_ROOT/test/MHDG-NGammaTiTeNeutral-parall-2D" .
cp ../transport-1/Sol2D_mesh_DPe0.750E+00_DPai0.314E+06_DPae0.105E+08.h5 restart.h5
python "$HDG_ROOT/examples/diverted/plot.py" restart.h5 ../transport-1-plots
mpirun -np 4 --map-by ppr:2:socket:PE=3 --bind-to core \
    ./MHDG-NGammaTiTeNeutral-parall-2D mesh.msh restart.h5 > solve.log 2>&1
tail -40 solve.log
cd ..
```

Compare the model and effective coefficients in `transport.png`. Where
the core model falls below the floor, the effective diffusion flattens.
After checking the second result, continue with

```bash
cd transport-3
cp "$HDG_ROOT/test/MHDG-NGammaTiTeNeutral-parall-2D" .
cp ../transport-2/Sol2D_mesh_DPe0.500E+00_DPai0.314E+06_DPae0.105E+08.h5 restart.h5
python "$HDG_ROOT/examples/diverted/plot.py" restart.h5 ../transport-2-plots
mpirun -np 4 --map-by ppr:2:socket:PE=3 --bind-to core \
    ./MHDG-NGammaTiTeNeutral-parall-2D mesh.msh restart.h5 > solve.log 2>&1
tail -40 solve.log
cd ..
```

Check the stopping criterion in `solve.log` before comparing the three
solutions. In the last run, the update was 1.57 × 10⁻⁴, but the residual
before that update was 3.52 × 10⁻⁵ against a target of 1.05 × 10⁻⁶.
If you require both tests, set `newton_convergence = 'both'` and check
convergence again.

```bash
python "$HDG_ROOT/examples/diverted/plot.py" \
    transport-3/Sol2D_mesh_DPe0.300E+00_DPai0.314E+06_DPae0.105E+08.h5 transport-3-plots
```

At normalized poloidal radius 0.5, the effective particle diffusivity
follows the first two floors from 0.5 to 0.1 m²/s. In the last solve it
reaches about 0.069 m²/s, above the 0.01 m²/s floor. The calculated model
now sets the diffusivity there. The two pinch panels use separate vertical scales to show
the effect of suppressing pinch near the axis and separatrix.

For related changes to heating, recycling and flux limits, see
[Changing the physics](../parameters.md).

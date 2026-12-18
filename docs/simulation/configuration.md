# Configuring and preparing a simulation

For your own 2D `NGammaTiTeNeutral` case, [build the solver](../installation.md)
and choose a template below. For a worked example, follow the
[diverted plasma tutorial](../../examples/diverted/README.md).
The [installation check](../../README.md#first-checkpoint-and-plot)
generates its own mesh and plasma.

## Choose a starting configuration

Copy a template from `test/` to `param.txt` in a fresh run directory.
Set the input paths, boundary tags and recycling fractions for your case.
**The templates start with zero puff.** Carry your chosen `puff` in
particles/s into each restart.

| Template | Intended use | Starting state |
| --- | --- | --- |
| [param_initial.txt](../../test/param_initial.txt) | Short Ohmic startup at high diffusion | Gmsh mesh and stationary equilibrium |
| [param_diffred.txt](../../test/param_diffred.txt) | Successive quasi-steady states with reduced diffusion | Saved plasma, using its embedded mesh |
| [param_steady.txt](../../test/param_steady.txt) | Steady solve at specified fixed diffusion | Saved plasma, using its embedded mesh |
| [param_moving.txt](../../test/param_moving.txt) | Adaptive physical time with puff feedback | Saved plasma, equilibrium series and density target |
| [param_reference.txt](../../test/param_reference.txt) | Annotated Ohmic startup with adaptive diffusion continuation | Gmsh mesh and stationary equilibrium |

The four short templates enable Ohmic heating and
[Newton snapshots](restart-and-output.md#output-configuration-and-filenames).
Snapshots with the same iteration number are overwritten at each step.

- For additional heating, enable `external_heating` to read
  [heating.h5](../inputs/heating.md) or set `ion_power` and `electron_power`
  in watts in [GAUSSIAN_SOURCE_LST](../inputs/gaussian-sources.md).
  The powers add if you use both.
- `flux_limiter` limits heat flux on open field lines. On closed surfaces
  the templates use the
  [mean-free-path correction](../models/heat-flux-limiter.md#mean-free-path-correction).
  The [neutral limiter](#optional-neutral-limiter-and-balance-reporting)
  uses the ion temperature with a 5 eV floor.
- See [Changing the physics](../../examples/parameters.md) for examples
  of sources, feedback and the legacy 50 eV conductivity ceiling.

| Namelist | Contents |
| --- | --- |
| `SWITCH_LST` | Model switches, steady/pseudo-time selection, initialization and mesh-reading options |
| `INPUT_LST` | Equilibrium/current/heating paths, auxiliary namelists and output directory |
| `PHYS_LST` | Diffusivities, puff, recycling, effective charge and other physical coefficients |
| `GAUSSIAN_SOURCE_LST` | One optional group per Gaussian shape with nominal full-torus rates, forces and powers |
| `TIME_LST` | Time units, integration scheme, intervals and stopping settings |
| `NUMER_LST` | Newton/time-convergence tolerances, damping and numerical boundary settings |
| `ADAPT_LST` | [Mesh adaptivity](../numerics/adaptivity.md), optional element cap and geometry path |
| `LSSOLV_LST` | Linear solver and preconditioner |
| `UTILS_LST` | Output frequency and balance diagnostics |

Relative paths start in the run directory. Create the directory named
by `save_folder` and keep its trailing `/`.

## Prepare geometry and physical inputs

Tag the wall, pump and puff curves in Gmsh. Pass the mesh on the command
line and set `geometry_path` in `ADAPT_LST` to its matching `geometry.geo`
for remeshing. You can also [start from the geometry](restart-and-output.md#starting-from-a-gmsh-geometry).

Check `bcflags` in `PHYS_LST`. Gmsh group 2 (`OUT`) maps to solver flag 9.
The templates set `bcflags(9) = 50` for the Bohm wall, `bcflags(5) = 55`
for the pump and `bcflags(6) = 56` for the puff. For ripple, set `R0` in
`GEOM_LST` to the coil centre radius in metres.

Create `res/` in each run directory for temporary meshes, even if you
save solutions elsewhere.

```bash
mkdir -p res
```

### Choose the triangular mesh order

Use complete Gmsh triangles of one order, **P1 through P8**.
The startup template uses `set_2d_order = .true.` and `order_2d = 8`
in `SWITCH_LST`. We recommend P8 for the diverted example.

| Starting input | How to choose the order |
| --- | --- |
| Linear (P1) `.msh` | Set `order_2d`. The solver uses `geometry_path` to raise the order. |
| Higher-order (P2–P8) `.msh` | Match the file (e.g. `order_2d = 4` for P4) or set `set_2d_order = .false.`. To change degree, start from P1 or regenerate from the geometry. |
| Tagged `.geo` | Use `order_2d` or disable `set_2d_order` to keep the geometry's order. |
| Checkpoint with `readMeshFromSol = .true.` | Keep the saved mesh and degree. |

### Check spatial resolution

The [diverted example](../../examples/diverted/README.md) used about 700 P8
triangles initially and 1,600 at steady state after
[anisotropic adaptation](../numerics/adaptivity.md#directional-triangles).
Check convergence by comparing upstream profiles, target temperatures and
peak heat fluxes on a finer mesh.

### Supply the physical inputs

Set file paths in `INPUT_LST`. The solver infers array sizes from HDF5.

| Input | What to check |
| --- | --- |
| [Magnetic equilibrium](../inputs/equilibrium.md) | Grid, flux convention, current and time range |
| [Heating](../inputs/heating.md) | Ion and electron power densities in W/m³ |
| [Puff, effective charge and feedback](../inputs/controls.md) | Schedules, density targets and measurement chords |
| [Reduced transport](../../test/transport_model.nml) | With `transport_1d = .true.`, set `transport_model_path` to the model namelist. |
| [Impurity radiation](../../test/impurity_model.nml) | With `impurity_radiation = .true.`, set `impurity_model_path`. Give concentrations as fractions of electron density. |

Put any impurity concentration schedule in the impurity namelist.
See [control settings](../inputs/controls.md#configuration) for feedback options.

## Obtain an initial plasma and reduce diffusion

Start with high diffusion to smooth the initial gradients, then reduce
it before interpreting the plasma. Keep the same wall, sources and
normalization across restarts.

### Start from the mesh

Use `param_initial.txt` with a [triangular mesh](#choose-the-triangular-mesh-order),
`geometry.geo` and a stationary `equilibrium.h5`. Copy the
[serial executable](../installation.md#serial-pastix) from `test/` into
each run directory. For [MPI](../installation.md#running-with-mpi), use
the parallel executable with your MPI launcher.

```bash
./MHDG-NGammaTiTeNeutral-serial-2D mesh.msh
```

The template starts all four plasma diffusivities at 20 m²/s and allows
five pseudo-steps starting at 0.1 ms. Within a step, `tNR` tests the Newton
update. When the time residual falls below `tTM`, the solver saves the
stage and tries to halve the diffusivities (`diffred = 0.5`).
[Adaptive recovery](time-stepping.md#adaptive-diffusion-continuation) can
reduce the timestep or the diffusion cut.

For a new mesh, check the first steps before increasing `nts`.
The [diverted example](../../examples/diverted/param_initial.txt) combines
startup and reduction with `tTM = 5e-7`. Its first step is 1 s and the
[timestep doubles](time-stepping.md#timestep-growth) after two consecutive
easy steps. The generic template uses `tTM = 1e-8` with growth off.

### Continue diffusion from a saved state

Skip this step if you already have a converged stage near your target.
Otherwise, in `param_diffred.txt` match `diff_n`, `diff_u`, `diff_e` and
`diff_ee` to the saved stage. The solver takes these values, `dt0` and
`diffred` from the new input. The 100 s first step suits late continuation.
Choose a shorter step after a cold start. The 1,000-step budget includes
completed steps discarded during recovery.

```bash
./MHDG-NGammaTiTeNeutral-serial-2D mesh.msh /path/to/initial_solution.h5
```

### Select a steady restart

Choose a completed diffusion stage with a time residual below `tTM` in the
log. Skip `_partial` files (budget exhausted), `_NR` files (Newton iterates)
and numbered pseudo-steps. Check the saved diffusivities in m²/s before
choosing the steady values.

```bash
python - /path/to/reduced_stage.h5 <<'PYTHON'
import sys
import h5py

with h5py.File(sys.argv[1]) as checkpoint:
    params = checkpoint["simulation_parameters"]
    scale = params["adimensionalization/diffusion_scale"][0]
    for key in ("diff_n", "diff_u", "diff_e", "diff_ee"):
        print(key, params["physics"][key][0] * scale, "m²/s")
PYTHON
```

Set the four fixed diffusivities in `param_steady.txt`. The generic steady
and moving templates use 0.5 m²/s. The [diverted example](../../examples/diverted/README.md)
restarts from 1.25 m²/s and uses 1 m²/s for both calculations.
The [restart](restart-and-output.md#starting-from-a-saved-solution) reads
the embedded mesh. Keep the mesh argument and matching geometry.

```bash
./MHDG-NGammaTiTeNeutral-serial-2D mesh.msh /path/to/reduced_stage.h5
```

Check Newton convergence, particle and power balances, upstream density
and divertor temperatures before advancing.

## Advance a moving equilibrium

Start from a steady plasma matching the magnetic topology at `t_start`.
Check the axis, separatrix and strike points. Keep the same transport
settings and reference scales.

The generic `param_moving.txt` covers 0 to 0.1 s with a 1 ms first step.
Keep `t_start` and `t_final` within the equilibrium and control histories.
Choose `dt_max` to resolve their variations.

- **Puff feedback** (`target_variable = 1` in the template) starts from
  the steady puff. Supply the chord and two-way density target in m⁻² in
  `target_density.h5`. Check the [controller gains](../inputs/controls.md#feedback-gains).
- **Fixed puff** (`target_variable = 0` in the [diverted example](../../examples/diverted/param_moving.txt))
  uses `puff = 4e19` particles/s with `puff_path` unset. No target file is needed.

```bash
./MHDG-NGammaTiTeNeutral-serial-2D mesh.msh /path/to/steady_solution.h5
```

Check the time, equilibrium and puff at the first accepted step.
A [physical restart](restart-and-output.md#starting-from-a-saved-solution)
continues the saved clock and feedback history. For IMAS export and
readback, follow the [notebook replay](demo-data.md#run-a-short-imas-example).

## Reducing the 1D transport floors

Start from the steady plasma. Set `transport_1d = .true.` in `SWITCH_LST`
and supply `transport_model.nml`. The [diverted case](../../examples/diverted/transport_model_1.nml)
uses Bohm/gyro-Bohm transport in the core. Check the
[geometric particle pinch](../models/transport-1d.md#pinch-model-and-equation-selection)
(`pinch_model = 2`). The example uses `c_pinch = -1` (inward) and the
generic model uses `c_pinch = 0.5` (outward).

The four `diff_*_min_phys` values bound the calculated diffusivities
before radial blending. The [generic model](../../test/transport_model.nml)
sets them to 0.01 m²/s. The [diverted example](../../examples/diverted/README.md#4-explore-reduced-transport)
lowers them together through **0.5 → 0.1 → 0.01 m²/s** while reducing
the SOL background. To isolate the effect of the floors, keep the
background fixed.

Restart each steady solve from the previous converged solution. Check the
transport profiles, density and target temperatures before the next cut.

## Parameter scans and convergence

Vary `puff`, `Re` or the background diffusivities in `PHYS_LST`. Use smaller
increments if Newton fails to reconverge.

| Entry | Diffusivity in m²/s |
| --- | --- |
| `diff_n` | Plasma density |
| `diff_u` | Parallel momentum |
| `diff_e` | Ion energy |
| `diff_ee` | Electron energy |

### Newton damping

Each Newton solve starts the damping schedule afresh. The default schedule
proposes **23%** of the correction at iteration 1, **55%** at 10 and
**89%** at 20.

`dumpnr_min = 0.1` and `dumpnr_max = 1` set the asymptotes of the tanh
schedule. Lower `dumpnr_n0` (default 10) to move the midpoint earlier.
Lower `dumpnr_width` (default 10) to steepen the transition.
[Positivity backtracking](../numerics/newton-formulation.md#backtracking-for-density-and-temperature-positivity)
can reduce the step below the printed `NR dumping factor`. The solver
divides the update error by the accepted factor before testing `tNR`.

### Exploratory steady puff scans

[puff_scan.py](../../tools/puff_scan.py) runs HDG one point at a time.
Use a completed 2D steady checkpoint as the seed. The wrapper reads its
puff in particles/s and starts two independent
restart chains, one toward each bound. Each chain restarts from its last
accepted solution and grows its step by 50% after a success. A normal
finish with final HDF5 output is accepted both on convergence and at the
Newton iteration limit, subject to the mesh cap. A failed Newton solve or
mesh-cap rejection halves the attempted step. A direction finishes when
it reaches its bound or rejects a step at the minimum. An unrecognized
failure pauses the scan for log inspection.

Create a Python virtual environment once and install `h5py` in it.
On a cluster with environment modules, use the same Python module for
setup and batch execution. Substitute your cluster's module name and
storage paths for the examples below.

```bash
module load python/3.11.7  # Example module name.
python3 -m venv "$WORK/venvs/hdg-scan"
"$WORK/venvs/hdg-scan/bin/python" -m pip install --only-binary=:all: h5py
"$WORK/venvs/hdg-scan/bin/python" -c 'import h5py; print(h5py.__version__)'
```

For Slurm runs, submit from `test/`. Keep the account, partition, task count, walltime,
HDG modules and OpenMP settings from your working batch script. After
loading the HDG modules, use the example
[scan settings](../../test/puff-scan.example.ini) to prepare your local
configuration.

```bash
cp puff-scan.example.ini puff-scan.local.ini
```

Set the seed path, scan directory and puff limits in your copy. Paths in
`[scan]` are relative to the INI file and can use environment variables.
Command-line flags still work and override the corresponding INI values.
The batch launch can then use just the config argument.

```bash
module load python/3.11.7 || exit 1
cd "$SLURM_SUBMIT_DIR" || exit 1
"$WORK/venvs/hdg-scan/bin/python" ../tools/puff_scan.py \
    --config puff-scan.local.ini
```

- For a login-node check, run the Python command from `test/` with
  `--dry-run`. It reads the seed and prints the effective INI settings and
  next puff or fallback restart in each direction without launching HDG
  or creating an attempt directory.
- The default uses
  `mpirun -np "$SLURM_NTASKS" --map-by slot:PE="$SLURM_CPUS_PER_TASK" --bind-to core`
  with one CPU per task if `SLURM_CPUS_PER_TASK` is unset. Use
  `--launcher` to supply a different launcher. On a local workstation,
  pass an explicit launcher such as `--launcher 'mpirun -np 4'` or use
  `--launcher env` to run a serial executable directly.
- For a positive seed, each direction starts with a trial increment of
  30% of its last accepted puff by default, subject to the fraction limits
  and the puff bound. Growth and
  rejection update the fraction carried forward. Use `relative_step`
  to set the initial fraction. The minimum (`min_relative_step`)
  defaults to one sixteenth of the initial fraction, and the maximum
  (`max_relative_step`) defaults to four times the initial fraction,
  capped at 100%. A lower bound of zero requires a 100% maximum or
  absolute steps so the scan can reach zero.
- Set `step`, `min_step` or `max_step` for absolute steps in particles/s.
  With an absolute step, `min_relative_step` can still specify a minimum
  that scales with puff. With a zero seed and no step settings, the first
  increment is one eighth of the upward span. Existing scans resume with
  the step mode recorded in `scan.json`.
- Optionally add `--max-attempts 2` to cap a trial invocation at two
  HDG launches, including fallback stages. The default has no attempt limit.
- Use your stationary steady template. For steady trials, the wrapper edits
  `PHYS_LST/puff` and `INPUT_LST/save_folder` in the copy. Use absolute paths for active
  shared inputs, including paths in auxiliary namelists. Current executables
  use embedded Fekete nodes. Supply `--fekete /path/to/positionFeketeNodesTri2D.h5`
  when using a legacy executable or a custom table.
- For adaptive cases, use the embedded mesh with `readMeshFromSol=.true.`
  and set `ADAPT_LST/max_elements` in the template. With a fixed external
  mesh, supply `--mesh /path/to/mesh.msh`.
- Each attempt directory contains its `param.txt`, `hdg.log` and `res/`.
  `scan.json` records outcomes, input restart files and both branch
  endpoints. Slurm enforces the batch walltime. To continue after an
  interruption, submit the same scan command with the same output directory.
  The wrapper retries the interrupted point in a fresh directory from the
  last recorded accepted solution.

The furthest accepted puff depends on the chosen seed, solver limits, mesh
cap and step range. Physical stability needs its own assessment.

#### Adaptive physical-time fallback

Set `enabled = true` in `[fallback]` to try physical evolution at a puff
rejected at the minimum increment. The fallback uses the last accepted
steady checkpoint in that direction, with its embedded mesh. It holds
the failed target puff fixed from zero physical time and uses the same
diffusion and mesh cap. Use a stationary equilibrium and heating, with
constant impurity concentrations when impurity radiation is active.
The physical deck selects constant puff, recycling and Zeff so that
switching to explicit time stepping keeps the steady input coefficients.
Set `pertini = 0` so a restart uses the saved plasma without adding a perturbation.

Choose `t_final`, `dt0`, `dt_min` and `dt_max` in seconds, with
`0 < dt_min <= dt0 <= dt_max` and a positive horizon. The fallback uses
[adaptive BDF1](time-stepping.md), timestep reduction on failure, growth
after qualifying easy steps and the Newton predictor by default.
`freqsave` sets the number of accepted steps between saves and defaults
to one. Increase it to reduce HDF5 output at the cost of more steps to
recompute on resume. The example's times illustrate the input format.
Choose times for the case being scanned.

| Fallback outcome | Scan behavior |
| --- | --- |
| `transient_complete` | Physical time reached `t_final`. HDG retries the steady solve at the same puff using the transient endpoint. |
| `steady_reconverged` | The steady retry met its Newton tolerance. The scan accepts the puff, resumes with the recovered puff increment and includes the solution in the steady summary. |
| `steady_iteration_limit` | The steady retry finished normally at its Newton limit with a valid checkpoint within the mesh cap. The scan accepts the puff and the summary records `Newton iteration limit` as the finish reason. |
| `steady_retry_failed` | The steady retry was rejected. The direction stops and the transient result remains available. |
| `transient_failed` | Adaptive evolution stopped before `t_final`. The direction stops and any accepted physical checkpoint remains available. |

`scan.json` records the failed puff, the steady seed, the fallback
settings, the stage, and the latest accepted physical checkpoint. The
files and logs from physical evolution go in `fallback/`. On resubmission,
the wrapper uses the latest readable accepted step and its saved time
and timestep proposal, or the steady seed if no physical step was saved.
It retains the original `t_final`. A checkpoint already at `t_final`
goes directly to the steady retry. Keep the same INI values and scan
directory for resume. To enable fallback on a scan previously configured
without it, start a new scan from the last accepted steady checkpoint.

#### Collect scan checkpoints

After the job ends, point [summarize_puff_scan.py](../../tools/summarize_puff_scan.py)
at the scan directory. It gathers the initial seed and the accepted
checkpoints in `accepted/` under names such as `3.00e20.h5`. The helper
uses the same number of decimal places for every file, starting at two
and increasing until all names are distinct. Refreshing the summary can
update those names. The `summary.csv` records the full puff value,
direction or seed, mesh element count, and finish reason. The helper uses
hard links for the solutions and copies the seed if it is on another
filesystem. Use `--seed /path/to/seed.h5` if the original seed was moved.

```bash
"$WORK/venvs/hdg-scan/bin/python" ../tools/summarize_puff_scan.py "$SCRATCH/puff-scan"
"$WORK/venvs/hdg-scan/bin/python" ../tools/summarize_puff_scan.py "$SCRATCH/puff-scan" --prune --dry-run
```

Remove `--dry-run` from the second command to apply the cleanup. It removes
rejected and interrupted steady attempt directories and extra files in
accepted steady attempts' `res/` directories. For each finished fallback,
it removes intermediate solution files and keeps the latest accepted
physical checkpoint, if any, plus the logs and namelists from every launch.
Pending fallbacks retain all files for resume. The seed, accepted steady
checkpoints and their logs and namelists, and `scan.json` are kept.

## MPI mesh partitioning

For toroidal 3D runs, set `npartor = 1` in `NUMER_LST`. MPI divides the
poloidal mesh, and each rank holds every toroidal sector for its part of
that mesh. Independent toroidal partitioning is unsupported. Increase
`ntor` to refine the toroidal grid without changing the MPI layout.

`dd_metis` in `SWITCH_LST` defaults to `.true.` for initial mesh partitioning
and repartitioning after remeshing. MPI builds with METIS use it for 2D
meshes and the poloidal mesh of a toroidally extruded 3D case. Set `dd_metis`
to `.false.` to select geometric partitioning. The solver also uses geometric
partitioning if METIS is unavailable or returns an empty partition. The setting
has no effect on one MPI rank.
METIS keeps its cell partitions and assigns them to ranks to reduce the
estimated peak workload from ghost elements and owned faces.

The [MPI build](../installation.md#mpi-with-pastix) checks for METIS
automatically. Check the final build summary. Use `METIS=yes` to require
METIS or `METIS=no` to disable it. For a separate installation, set
`METIS_DIR` to the prefix containing `include/metis.h` and `lib/` or `lib64/`.
On [Pitagora](../installation.md#pitagora-dcgp), load the matching METIS
module if needed.

## Linear-solver selection

If you omit `sollib` in `LSSOLV_LST`, the solver uses PaStiX (1) when
available, then PETSc (3), then PSBLAS (2). You can select any library
included in the build. This example uses PETSc with direct MUMPS factorization.

```fortran
  sollib = 3
  kspmethd = 'KSPPREONLY'
  pctype = 'PCLU'
  petsc_factor_solver = 'mumps'
```

An empty `petsc_factor_solver` retains PETSc's default factorization package.
An explicit selection requires `PCLU` and an available backend. See the [build instructions](../installation.md)
for selecting the linked solver libraries.

PETSc (`sollib = 3`) defaults to `coo_assembly = .true.` in `LSSOLV_LST`. This
registers trace matrix coordinates once and updates the coefficients in
subsequent Newton iterations. The solver rebuilds the coordinate pattern when
it recreates the matrix after a mesh change. Set `coo_assembly = .false.` to
use row-wise insertion. Other solver libraries ignore this setting.

The PETSc interface does not expose optional trace-matrix permutation or
scaling of the multigrid matrices. A factorization package can still apply
its own ordering during LU factorization.

For iterative PETSc solves, `igz = .true.` (default) starts from zero.
With `igz = .false.`, absolute Newton uses the current trace on owned
unknown faces, including after a restart. PETSc must then take at least
one Krylov iteration before accepting convergence. This prevents an
unchanged trace from passing the Newton update test. The requested
`rtol` and `atol` keep their usual PETSc meaning. Incremental Newton starts
from zero and `KSPPREONLY` ignores the initial guess.

If FGMRES reports a nonfinite residual with an exactly satisfied initial
guess, retry with `igz = .true.`. Forcing a first iteration can make
PETSc 3.26 normalize a zero residual.

For polynomial multigrid, a three-level example for degree four is

```fortran
  sollib = 3
  pctype = 'PCMG'
  kspmethd = 'KSPFGMRES'
  kspnorm = 2
  mglevels = 3
  mgtypeform = 1
  mgcycletype = 1
  rprecond = 1
```

Leave `petsc_factor_solver` empty. Set `mglevels = 2` for one coarsening
step. At step $i$ starting at one, each degree $p$ becomes
$\max(1,\lfloor p/(2i)\rfloor)$, using the original fine degree.
For example, degree four gives 4 → 2 → 1. In 3D the toroidal degree follows
the same rule independently. Each step must reduce at least one degree.
The mesh geometry and integration points stay fixed across levels.

Choose `mgtypeform` 1 for multiplicative, 2 for additive, 3 for full
multigrid or 4 for Kaskade. For multiplicative cycles, `mgcycletype` 1
selects a V-cycle and 2 a W-cycle. GMRES smoothers use restricted additive
Schwarz with one subdomain per rank and an overlap of three. Local solves
use LU on the finest level and ILU(1) on intermediate levels. The coarsest
level uses direct LU. Multiple MPI ranks require a distributed LU backend
such as MUMPS for this solve. In 3D use triangular poloidal elements and
the [poloidal MPI layout](#mpi-mesh-partitioning).

The outer solver uses flexible GMRES because the Krylov smoothers can
change the effect of a cycle from one iteration to the next. With multiple
levels, the legacy setting `kspmethd = 'KSPGMRES'` also selects flexible
GMRES and applies `gmresres` as its restart length (default 30).

Use `rprecond = 1` to rebuild the preconditioner at every Newton update.
With multilevel `PCMG`, `rprecond = 4` rebuilds on the first update and
again when the previous outer iteration count reaches `kspitmax` or
rises by at least 25% over the count at the last rebuild. All levels
follow the same reuse decision.

## Bohm wall recycling

In `PHYS_LST`, `recycle_plasma_diffusion = .false.` is the default;
set `.true.` to restore the previous raw ion diffusion contribution.
See the [wall recycling model](../models/wall-recycling.md) for the flux laws,
balance interpretation, saved setting and restart behavior.

## Optional neutral limiter and balance reporting

In `PHYS_LST`, the neutral diffusion bounds default to `diff_nn_min = 1`
and `diff_nn = 2e8` m²/s. Setting only `diff_nn` gives a lower bound of
`10 * diff_n`.

The neutral flux limiter is selected in `PHYS_LST`:

| Entry | Meaning |
| --- | --- |
| `neutral_flux_limiter_mode` | `'lagged_flux_limiter'` (default for thermal neutrals) or `'off'` |
| `neutral_flux_limiter_tn_source` | `'ti'` (default), using local ion temperature, or `'fixed'` |
| `neutral_flux_limiter_tn_eV` | Temperature for the free-streaming flux cap in eV. In `'ti'` it sets a lower bound on the local regularized ion temperature used by the cap (default 5 eV). In `'fixed'` it sets the cap temperature directly and must be positive. |
| `neutral_flux_limiter_eps` | Nonnegative flux regularization in m⁻² s⁻¹ |
| `neutral_flux_limiter_fs_flux_min` | Nonnegative minimum cap flux in m⁻² s⁻¹ |

For example, with `'ti'` and `neutral_flux_limiter_tn_eV = 2.5`, the cap uses
2.5 eV in colder cells and follows the local ion temperature in warmer cells.
Earlier versions ignored this setting in `'ti'` mode.

`neutral_flux_limiter_save_diagnostics = .true.` in `SWITCH_LST` saves the
nodal limiter fields in `diagnostics/neutral_flux_limiter/fields`. Each field
has one value per elemental solution node in the same order as `solution/u`,
including every prism in 3D. This setting also works with the limiter off.
Existing decks can use `neutral_flux_limiter_save_2d` as an alias. If both
keys are present, either true value enables the output.

Supported models default to `balance_diagnostics_mode = 'summary'` in `UTILS_LST`.

| Mode | Report |
| --- | --- |
| `'summary'` | Compact contents, inputs/outputs and total balances |
| `'equations'` | Individual equation balances |
| `'detailed'` | Physical, discrete and boundary-condition components |

Balance diagnostics cover `NGamma`, `NGammaTiTe`, `NGammaTiTeNeutral`, and
`NGammaTiTeNeutralGamma` in 3D.
For `NGamma` the density variable must be conservative (`logrho = .false.`).
The 3D totals refer to the modeled toroidal span. The 2D thermal plasma and
temperature-neutral diagnostics use the full torus for axisymmetric cases.

Puff and pump act on the wall by default. With
`neutral_wall_sources_in_elements = .true.`, the solver spreads them over
the adjacent elements. The pump then uses the element neutral density
evaluated at the wall instead of the independent HDG trace. The balance
reports relocated rates as volume terms. Neutral absorption remains a wall
loss when `Re_n` or `Re_n_pump` is below one. The lagged neutral flux limiter
can be enabled with either placement.

Enter puff in particles per second and pump speed in cubic metres per
second for the full torus. The solver divides each by its corresponding
full-torus wall area. The 3D balance integrates the resulting flux over
the modeled sector. For an axisymmetric extrusion with an axisymmetric
wall trace, this gives the 2D rates multiplied by `tmax/(2*pi)`.

Physical wall reporting covers Bohm, BohmPump and BohmPuff boundaries. If
the mesh has other physical boundary types, the solver warns and writes
`diagnostics/physical_boundary_complete = false`. The physical balance and
the independent BC residual can then have incomplete boundary coverage.
Set `printint = 0` to keep enabled diagnostics in HDF5 without the terminal tables.

`line_integrated_density_diagnostics = .true.` in `UTILS_LST` adds chord-density
reporting at the same Newton assembly point as balance diagnostics, also when balances are off.
The default chord spans the mesh at $Z=0$. To override it, set
`density_chord = R1,Z1,R2,Z2` in metres in `INPUT_LST`. Reporting defaults off.
`density_chord` controls reporting only; feedback retains its HDF5 chord.
Different chords produce a one-time warning when the feedback curve loads.
See [chord-density reporting](../inputs/controls.md#optional-chord-density-reporting)
for the two chord-length normalizations. Feedback is unchanged.

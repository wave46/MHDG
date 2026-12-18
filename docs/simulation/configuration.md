# Configuring and preparing a simulation

This guide covers the existing parameter templates, case inputs and the
high-diffusion initialization workflow for the 2D `NGammaTiTeNeutral` model.
It is a starting point for preparing a case, not a catalogue of every model
or namelist entry. Installation and basic commands remain in the
[root README](../../README.md).

## Choose a starting configuration

The solver reads `param.txt` from its working directory. Copy an appropriate
template from `test/`, then set the paths and physical parameters for your
case before running:

| Template | Intended use | Starting state |
| --- | --- | --- |
| [param_initial.txt](../../test/param_initial.txt) | Short Ohmic startup at high diffusion | Gmsh mesh and stationary equilibrium |
| [param_diffred.txt](../../test/param_diffred.txt) | Successive quasi-steady states with reduced diffusion | Saved plasma, using its embedded mesh |
| [param_steady.txt](../../test/param_steady.txt) | Steady solve at specified fixed diffusion | Saved plasma, using its embedded mesh |
| [param_moving.txt](../../test/param_moving.txt) | Adaptive physical time with puff feedback | Saved plasma, equilibrium series and density target |
| [param_reference.txt](../../test/param_reference.txt) | Annotated Ohmic startup with adaptive diffusion continuation | Gmsh mesh and stationary equilibrium |

The four short templates use the 2D thermal neutral model with Ohmic heating.
Check the boundary tags, recycling fractions and puff rate (initially zero).
They enable [Newton snapshots](restart-and-output.md#output-configuration-and-filenames).
Later steps overwrite snapshots with the same Newton iteration number.

The [heat flux controls](../models/heat-flux-limiter.md) are independent.
`flux_limiter` limits open-field heat flux. On closed surfaces the 2D grid
default is `core_heat_conduction_mode = 'mean_free_path'`. Uncomment that
line to select another model. The [neutral limiter](#optional-neutral-limiter-and-balance-reporting)
uses the local ion temperature with a 5 eV floor.

For additional heating, set `external_heating = .true.` to read ion and
electron power densities from [heating.h5](../inputs/heating.md), or set
`heating_power` in watts for a Gaussian centred relative to the magnetic
axis. The two sources add. Check the widths in metres and the ion fraction
before enabling the Gaussian. Both sources start off. For independent
particle, momentum and heating profiles, use the optional
[Gaussian volume sources](../inputs/gaussian-sources.md).

The adaptive templates try mesh recovery before reducing the timestep on
[recoverable failures](time-stepping.md#failure-recovery). During diffusion
continuation the solver can also [retry a smaller diffusion cut](time-stepping.md#adaptive-diffusion-continuation).
Growth and the Newton predictor start off. Check `dt_max` before enabling
growth. For a transient, choose a cap that resolves the input histories.

The main blocks used in this guide are:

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

Paths are relative to the working directory unless absolute. Create the
output directory selected by `save_folder`; retain its trailing `/`.

The startup defaults for `diff_n`, `diff_u`, `diff_e`, `diff_ee` and
`diff_vort` are 20 m²/s. These artificial diffusivities help initialize the
plasma. Use [diffusion continuation](time-stepping.md#adaptive-diffusion-continuation)
to reach the intended transport before interpreting the solution.

## Prepare geometry and physical inputs

Prepare a Gmsh geometry describing the wall and the boundary regions used
for puffing, pumping and other boundary conditions, then generate the mesh.
Mesh and `.geo` files can be stored anywhere: supply the mesh path on the
command line and set `geometry_path` in `ADAPT_LST` to the corresponding
geometry when using mesh adaptivity (default `geometry.geo`).

In `PHYS_LST`, `bcflags(1:10)` defaults to `1,50,1,1,55,56,50,2,50,50`.
These indices are solver boundary flags. The Gmsh reader maps physical
group 2 (`OUT`) to solver flag 9. Flags 5 and 6 select the pump and puff.

For ripple, set `R0` in `GEOM_LST` to the actual coil centre radius in
metres. An incorrect radius can place the coil inside the plasma mesh.

Create `res/` inside the working directory used for the run:

```bash
mkdir -p res
```

The solver uses this directory for temporary mesh files during preprocessing
and adaptation, independently of the input locations and `save_folder`.
The regression harness creates it when preparing runs; create it yourself
for a standalone launch.

Mesh size is case dependent. Example sizes are roughly 1000 P8 elements as
an adaptive starting mesh for TCV, and 10 thousand P8 elements for WEST
without adaptivity, refined near targets and the far-SOL wall. These are
examples, not resolution criteria; assess the mesh for your geometry and
plasma gradients.

Configure input formats and scientific conventions using the authoritative
guides:

| Input | Configuration and conventions |
| --- | --- |
| Magnetic equilibrium and current | [Equilibrium input](../inputs/equilibrium.md): rectangular grids, fixed/moving histories, flux reconstruction and COCOS |
| Deposited ion/electron heating | [Heating input](../inputs/heating.md): power densities, independent time histories and normalization |
| Puff, effective charge and density feedback | [Controls](../inputs/controls.md): constant/scheduled choices, targets, chords and gains |
| Reduced 1D transport | [Transport model](../models/transport-1d.md): diffusion, pinch and topology settings |

Array sizes are inferred from the HDF5 datasets. Legacy dimension entries
remain accepted but do not set those sizes.

### Auxiliary model files

Select these in `INPUT_LST`:

| Path | Namelist | Used when |
| --- | --- | --- |
| `transport_model_path = 'transport_model.nml'` | `TRANSPORT_MODEL_1D_LST` | `transport_1d = .true.`; see the [transport guide](../models/transport-1d.md) and [sample](../../test/transport_model.nml) |
| `impurity_model_path = 'impurity_model.nml'` | `IMPURITY_RADIATION_LST` | Required with `impurity_radiation = .true.`; see the [sample](../../test/impurity_model.nml) |

Impurity names (`'N'`, `'W'`) and concentrations are arrays, with nonnegative
concentrations expressed as fractions of electron density. The concentration
schedule path also belongs in this auxiliary file; its selection and feedback
rules are in the [controls guide](../inputs/controls.md#configuration).

## Obtain an initial plasma and reduce diffusion

The templates use constant plasma diffusivities, with reduced 1D transport
and imported diffusion profiles off. This workflow uses three launches. Keep
equilibrium, sources and boundary conditions consistent between stages,
and retain each stage's parameter file with its output.

1. **Initialize at high diffusion.** Use `param_initial.txt` with a linear
   or P8 triangular mesh, its matching `geometry.geo` and a stationary
   `equilibrium.h5` suitable for flux-derived fields and Ohmic heating.
   The solver starts at 20 m²/s. The total timestep budget (`nts = 5`)
   includes completed steps across all diffusion stages, even those later
   discarded during recovery.
   The initial step is `1e-4` s. Failed steps can retry down to `1e-6` s.
   [Adaptive diffusion continuation](time-stepping.md#adaptive-diffusion-continuation)
   can reduce diffusion within this first run. Before restarting, check the
   saved diffusivities and confirm the plasma state is finite and physically
   admissible.

   From `test/`, for example:

   ```bash
   mkdir -p res
   cp param_initial.txt param.txt
   # Edit param.txt for your inputs, physical parameters and output directory.
   ./MHDG-NGammaTiTeNeutral-serial-2D /path/to/mesh.msh
   ```

2. **Reduce diffusion through quasi-steady states.** Each launch starts
   from the diffusivities in `PHYS_LST`. Match them to the saved stage.
   The `param_diffred.txt` example allows 1000 pseudo-steps and starts at
   100 s for late continuation. Use shorter intervals after a cold start.
   Once the time residual meets `tTM`, the solver saves that stage and
   attempts the next diffusion with an initial multiplier of 0.5.
   Before enabling `transport_1d`, check the region and four diffusion
   floors in [transport_model.nml](../../test/transport_model.nml).

   ```bash
   cp param_diffred.txt param.txt
   # Edit param.txt for the same case and the intended reduction settings.
   ./MHDG-NGammaTiTeNeutral-serial-2D /path/to/mesh.msh /path/to/initial_solution.h5
   ```

3. **Reconverge at the desired fixed diffusion.** Select a converged stage
   near the desired diffusivity, use `param_steady.txt`, and set the exact
   coefficients in `PHYS_LST`. This performs the steady solve used as the
   starting point for subsequent scans or physical transients.

   ```bash
   cp param_steady.txt param.txt
   # Edit param.txt, including the exact desired diffusivities in PHYS_LST.
   ./MHDG-NGammaTiTeNeutral-serial-2D /path/to/mesh.msh /path/to/reduced_stage.h5
   ```

The restart templates use the saved solution's embedded mesh. The mesh
argument remains required; when `readMeshFromSol = .false.`, it must instead
identify the mesh matching the saved solution. See
[restart configuration](restart-and-output.md#starting-from-a-saved-solution).

An output marked `_partial` reached the step budget before convergence.
Use a converged stage for the steady solve. For example, five successful
halvings from 20 m²/s give 0.625 m²/s. Use that state to reconverge at
0.5 m²/s in the steady template.

### Parameter scans and convergence

From the fixed-diffusion steady solution, vary quantities such as `puff`,
`Re` or the plasma diffusivities:

| Entry in `PHYS_LST` | Coefficient | Input units |
| --- | --- | --- |
| `diff_n` | Plasma-density diffusion | m²/s |
| `diff_u` | Parallel-momentum diffusion | m²/s |
| `diff_e` | Ion-energy diffusion | m²/s |
| `diff_ee` | Electron-energy diffusion | m²/s |

Use smaller parameter increments if Newton fails to reconverge. Damping
controls `dumpnr_min`, `dumpnr_max`, `dumpnr_width` and `dumpnr_n0` belong
in `NUMER_LST`; they set the Newton damping profile. Mesh changes and
physical-time retries have their own configured recovery rules.

In the main solver, the same factor relaxes the complete Newton trial for
the conservative variables `u`, gradients `q` and face trace `u_tilde`.
The solver first computes the undamped trace and reconstructs the full local
trial, then blends all three arrays with their previous iterate. Prescribed
trace values remain imposed. A factor of one accepts the full trial; failed
linear solves or nonfinite trials restore the previous state. This changes
the iteration path, not the boundary conditions or the converged equations.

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

## Advance a moving equilibrium

Use `param_moving.txt` with a steady solution and its embedded mesh.
Set the physical time window (example 0 to 0.1 s) within the coverage of
`equilibrium_series.h5` and `target_density.h5`. The latter supplies the
chord and two-way integrated density target for [puff feedback](../inputs/controls.md)
(`target_variable = 1`). Review the gains and initial puff for the case.
For a constant puff, set `target_variable = 0`, specify `puff` and omit the
target file.

```bash
cp param_moving.txt param.txt
# Edit param.txt for the two histories, time window and steady-state transport.
./MHDG-NGammaTiTeNeutral-serial-2D /path/to/mesh.msh /path/to/steady_solution.h5
```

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

MPI builds default to `METIS=auto`. The build checks that it can compile
against `metis.h` and link to METIS, then uses the index width from the
header. If the check fails, the build warns when it starts and in the final
executable summary. Use `METIS=yes` to require METIS or `METIS=no` to
disable it explicitly.

Set `METIS_DIR` to the prefix containing `include/metis.h` and the library
in `lib` or `lib64`. The automatic check also uses `METIS_HOME`, the PETSc
installation or build prefix, and the compiler's search paths.

On Pitagora, source `Make.inc/init_vars_libs_pitagora.sh` from `lib/` as
usual. If the final summary reports geometric partitioning and you want to
use METIS, load the matching METIS module and set `METIS_DIR` to its prefix
if the module leaves `METIS_HOME` unset.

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
An explicit selection requires `PCLU` and an available backend; an unavailable
backend stops the run. See the [build instructions](../../README.md#building)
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

# MHDG regression tests

`python -m regression_tests` is the entry point for the MHDG scientific regression
harness. It builds selected solver variants, runs real limited and diverted cases in
isolated directories, checks convergence and output identity, and compares results
with accepted solutions or selected parallel layouts. Physical inputs, executables,
runs and goldens stay outside Git.

## Quick start: one warm check

From the repository root, install the Python requirements:

```bash
python -m pip install -r regression_tests/requirements.txt
```

Create the ignored `regression_tests/settings.local.json` with paths to an
existing build manifest and the accepted diverted golden:

```json
{
  "defaults": {
    "build": "/path/to/build/build_metadata.json",
    "bundles": {"diverted_case": "/path/to/diverted/golden_bundle"}
  }
}
```

```bash
python -m regression_tests check warm
```

This runs the five-equation 2D `NGammaTiTeNeutral` model. It restarts the
accepted diverted bootstrap solution on its saved mesh and reconverges it to
steady state with transport 1D off, W radiation on and diffusion at 16 m²/s.
The harness checks output identity and Newton convergence, then
compares the final mesh and solution fields with the accepted diverted warm
reference. For a read-only setup check before launching MHDG, use
`python -m regression_tests doctor warm`. Results are written under
`~/.cache/mhdg-regression` unless you set `run_root` as described below.

## How checks are organized

| Term | Meaning in this harness |
| --- | --- |
| **Case** | A real physical setup, such as limited or diverted, that names its input roles and available workflows. The files stay outside Git. |
| **Workflow** | A solver recipe: starting state, inputs, parameter changes, launches, expected outputs and comparison policy. |
| **Layout** | Executable type, MPI ranks and OpenMP threads for a launch. |
| **Suite** | Workflows for one case, their layouts, reference checks and selected cross-run comparisons. |
| **Profile** | An ordered selection of suites, possibly spanning cases. |
| **Bundle** | External input files mapped to case roles, with a manifest and checksums. |

Both real topologies use the five-equation
`NGammaTiTeNeutral` model for their warm, cold and feature checks. The limited
case also has one focused six-equation `NGammaTiTeNeutralGamma` check: an
analytical cold step with two Newton iterations, OpenMP agreement and detailed
diagnostics. That probe has no NeutralGamma golden reference. The diverted case also covers
axisymmetric 3D cold starts with `NGamma` and `NGammaTiTe` and a warm
`NGammaTiTe` restart. The 3D executables require PETSc with MUMPS.

The baseline uses automatic stabilization (`stab=2`), absolute Newton with
update-based stopping, and the shared heat closure. Bohm momentum diffusion
applies on all branches during cold bootstrap and follows the free-branch
weight during continuation. Damping schedules and Bohm angle and energy
thresholds come from the bundle.

For example, `diverted_case` + `baseline_warm` + `mpi4_omp4` specifies one
workflow run; the `warm` suite checks it against the diverted golden. The terms
used in the coverage table mean:

| Term | Meaning in this harness |
| --- | --- |
| **Warm / cold** | Warm restarts a saved plasma solution; cold initializes plasma without one. A cold *bootstrap* uses successive launches, or stages, to reach a converged state. |
| **Golden** | A published bundle containing accepted reference results for regression comparison. |
| **Fixed / adaptive mesh** | Fixed keeps the selected mesh; adaptive permits refinement. Matching meshes are compared directly; different meshes use sampled comparisons. |
| **Feature checks** | Selected physics changes compared with their own references:<br>• **Neutrals:** source relocation, pressure, perpendicular diffusion and flux limiters.<br>• **Transport 1D:** activation followed by staged diffusion-floor reduction.<br>• **Impurities:** radiation off, N and N+W radiation. |
| **Diagnostics** | Optional balance output checked for presence, consistency and, in selected parallel suites, agreement of totals. |

## Scientific coverage

| Selection | Purpose |
| --- | --- |
| `routine` | Diverted 2D warm golden, 3D NGammaTiTe warm golden on `mpi4_omp4`, and one short adaptive/source run with detailed balance diagnostics. |
| `routine-extended` | Routine checks plus 3D cold starts and comparisons, short neutral/impurity and moving-equilibrium checks, diffusion recovery, and a coarse aligned remesh. |
| `full` | All `routine-extended` checks, both topologies, complete cold bootstraps and transport activation, distinct diverted features, diffusion recovery and aligned remeshing, parallel comparisons, and full/short moving equilibrium. |

`full` starts with the `routine-extended` checks, including `routine`. Each
suite runs once per case. Use `python -m regression_tests check full --build`
to build all required variants and run them under one profile. Its 2D
cold evidence comprises adaptive three-stage bootstraps for limited and diverted
cases, plus an independent limited fixed-mesh bootstrap on the accepted adaptive
final mesh. Each bootstrap uses `time_init -> diffred -> steady`; transport is off
and the steady diffusion is 16 m²/s. Initialization requires valid finite output.
The later stages must meet the declared Newton limit. The fixed run starts from
analytical plasma, not the current adaptive solution. The limited suite also
compares the two completed bootstrap endpoints.

The shared adaptive bootstrap recipe enables divergence recovery with at most
2 divergence and 10 oscillation refinements per timestep, sets the oscillation
trigger `osc_tol=-3`, and uses the indicator threshold `thr_ind=1e-5`.
These harness overrides apply to both static cases and all three stages;
the final steady stage and the independent fixed bootstrap have adaptivity off.
Both steady topologies and moving equilibrium use the mixed evaluator with
`tol_est=5e-3`. The indicator uses physical density, ion temperature and electron
temperature (`quant_ind=1`, `n_quant_ind=1,7,8`); the estimator also includes
parallel velocity (`param_est=1,2,7,8`). The cold bootstraps enable positivity
backtracking. Both cold bootstraps and their warm baselines include Bohm momentum
diffusion on all branches. Transport, the separate Newton formulation comparison,
and moving equilibrium use the free-branch weight for momentum diffusion.
Recycling omits raw plasma diffusion.

The short source/adaptivity probe starts with analytical plasma on the diverted
coarse mesh. It relocates puff and pump into the elements and performs one
isotropic remesh with two Newton updates. It checks finite output, a changed
mesh, a retained adaptation output, and the relocated puff in the balance
diagnostics.

The two continuation probes start from the diverted bootstrap. `adaptive_aligned`
performs one BAMG remesh with gradient-length sizing, spacing ratio 0.4 and
maximum size 0.30 m, then converges on that mesh. It can compare valid differing
meshes at common physical points. The cross-mesh check gates the conservative
fields and reports finite gradients for review. `diffusion_recovery` uses an aggressive diffusion
cut and checks for a timestep halving, a smaller diffusion cut, and a converged
checkpoint at the recovered target. This functional check uses no separate golden.

Moving equilibrium shares the limited initial state through `bootstrap.json`,
a dependency descriptor containing the `legacy_case/bootstrap_reference` file
checksum. Select its containing bundle with `--bootstrap-bundle LIMITED` or
`defaults.bundles.legacy_case`. The state and mesh are linked directly into each
run. A different bootstrap is rejected before execution; an identical state can
be used after publication or relocation of its containing bundle.
Moving bundle 7.0.1 places `check_neutral_positivity` in `NUMER_LST`, where the
solver reads it. Use that template format for moving runs.

Run preparation anchors the main puff and density ramps to that state, preserving
their endpoints and timestamps, and resamples the short curves at their existing
times. The density-file start is twice the controller's 1000-point nearest-node
chord measurement in m⁻². Generated controls and their checksums belong to the
run. Restart workflows use the same original anchor, even when their actual
restart is a moving checkpoint. The later fixed-field ramp retains its own curve.

`golden refresh moving_equilibrium --bootstrap-bundle LIMITED` records the
selected dependency with the new references. Its source bundle supplies the
trajectory and control templates; refresh does not modify those files. Ordinary
checks use the recorded pin and never reselect a new starting state automatically.

The shared heat closure uses free-streaming fractions of 0.6 for ions and 0.3
for electrons, 150 keV conductivity caps, and mean-free-path core conduction.
The bootstraps use these settings from initialization and continuations inherit
them. The harness checks the saved activation, fractions, caps and core mode on
the existing outputs. The Fortran `check-heat-flux-limiter` and
`check-heat-flux-assembly` targets exercise the numerical heat laws directly.

`baseline_warm` restarts each bootstrap on its saved mesh with the same
Bohm momentum diffusion, so the Newton update checks restart consistency.
`newton_formulations` starts both formulations from the diverted bootstrap
and weights momentum diffusion by the free Bohm branch. This change produces
a measurable correction for the first-update and linear mismatch comparisons.
The two formulations otherwise share the same inputs and solver controls.
Run the pair with `check newton_formulations --build`.
Diverted golden refresh produces `newton_absolute_reference` and
`newton_incremental_reference` alongside the warm restart reference.
Each repeat is compared with its own golden. The cross-formulation comparison
uses the `newton_formulations` tolerances.
The regression build observes the assembled mixed equations before damping
through a private instrumented copy of the driver. Its own manifest records the
observation source and executable hashes. The observer reuses the normal Makefile,
configured compiler and libraries for the required variants. Ordinary producers
and other checks use the production executable from the main build manifest.
The check compares the first complete U/Q/trace changes and final fields,
verifies the saved formulation, and records both nonlinear residual histories.
It requires the first linear trial to reduce the mixed mismatch by the factor
in the `newton_formulations` tolerance profile. This measures the existing
assembled equations without a second physics assembly. It is separate from
nonlinear convergence, which retains the native update criterion. The strict
dense mixed-system/periodic fixture remains the algebra check.

Transport is a separate feature on **both** topologies. Its five stages lower the
transport diffusion floor through 8, 4, 2, 0.5 and 0.1 m²/s. The diverted case
also checks source relocation, neutral pressure, perpendicular neutral diffusion,
two neutral limiters, radiation off, N and N+W impurity radiation, and stored
magnetic/current fields against its own reference. Limited adds analytical
initialization and the focused NeutralGamma probe described above.

The `moving_equilibrium` bundle records its limited-bootstrap dependency and
supplies the magnetic/current trajectory and control templates. Its checks are:

- `moving_equilibrium`: the seven-step 80 ms transition to 0.56 s,
  plus a full discharge from the bootstrap to 0.50 s with prescribed 100 ms
  targets and temporal recovery.
  Recovery must reject a trial, save smaller accepted substeps, and reach the
  original endpoint. A second workflow restarts from the first accepted
  intermediate checkpoint and compares every replayed checkpoint with the
  uninterrupted recovery run, including fields, controller state and time/dt.
- `moving_equilibrium_restart`: restart the 80 ms run at step six and compare
  repeated step seven with the uninterrupted reference, then continue ten
  held-input 80 ms steps through step 17 at 1.36 s. This run produces the
  quasi-steady reference used to initialize the adaptive ramp.
- `moving_equilibrium_adaptive`: start from the regenerated 1.36 s quasi-steady
  checkpoint, hold the 0.56 s equilibrium fixed, and follow the supplied density
  ramp until 2.30 s. Start at 80 ms, allow growth by 1.2 up to 160 ms, and enable
  guarded Newton prediction. Check that a larger numerical step was actually
  accepted, that at least one predicted Newton guess reached convergence without
  fallback, and that the final remaining interval was shorter than the saved dt
  proposal. These are functional coverage requirements, not speedup or accuracy
  estimates; there is no hardcoded Newton count or growth schedule. Compare
  the final fields and controller state with the ramp's own golden. Zeff is fixed
  at one and impurity concentrations come from the impurity namelist.
- `moving_equilibrium_short`: retain the two-step prescribed-puff and
  recycling-feedback checks with off-knot controls for controller refactoring.
- `moving_equilibrium_parallel`: retain the short puff-feedback MPI1/OMP1 versus
  MPI4/OMP1 comparison, without another golden reference.

All other ME workflows use MPI4/OMP4. With both `saveNR` and `saveNR_debug`
off, these workflows write accepted timestep files only. The 80 ms and short
controller recipes retain legacy stepping with temporal reduction/growth and
prediction explicitly disabled. The 80 ms recipe keeps seven constant steps to
0.56 s; the canonical data explicitly holds the 0.50 s equilibrium through
0.56 s. Preparation copies selected supplied frames into a local
`inputs/equilibrium.h5`, preserves timestamps and primitive arrays, uses that
full filename as `field_path`, and leaves `jtor_path` empty.

Physical-time recipes use seconds and `t_final`. Preparation reads the saved
physical clock independently of the accepted-step number; a steady-state seed
instead starts at `t_start`. `time_step_s` selects the supplied-frame cadence
for prescribed recovery and the initial numerical dt for adaptive stepping.
`equilibrium_time_s` selects one supplied frame for a fixed-field run, preserving
its three-dimensional trajectory layout with one time sample. Omitted control
curves clear the local template paths so the namelist values remain constant.
Supplied curves must cover the actual start and final times; the harness never
repairs canonical timestamps or extends their coverage.

The case's `acceptance_checks` request observable rejection, growth, prediction,
intermediate-time restart or final clipping. Ordinary output must contain a
contiguous sequence of accepted steps with increasing physical time; each saved
dt must equal the difference between successive timestamps. Step counts may
exceed supplied frame counts. Failed predictor attempts do not satisfy the
prediction check, and rejected temporal trials must not appear as accepted saves.
Final clipping is checked against `Proposed_time_step_seconds` in the preceding
checkpoint, rather than assuming a smaller last dt proves clipping.

Golden refresh regenerates the complete dependency chain:

1. Full 80 ms producer writes its final reference and step-six checkpoint.
2. Step-six continuation consumes that new checkpoint, checks the step-seven
   overlap, and writes the 1.36 s quasi-steady reference.
3. Full 100 ms producer starts from the bootstrap, recovers failed intervals,
   reaches 0.50 s, and writes its final reference and an intermediate checkpoint.
4. Fixed-field adaptive ramp consumes the new quasi-steady output and writes
   its own final reference. Both short controller producers retain their goldens.
5. Candidate checks replay the intermediate restart using the new checkpoint
   and compare every suffix save with a fresh uninterrupted 100 ms run.

`checkpoint_outputs` accepts an embedded accepted-step number or the selector
`"first_intermediate"`. The latter selects the first accepted time between the
supplied equilibrium frames, so the recovery checkpoint is independent of how
many halvings were needed. The refresh dependency preflight excludes stale
outputs scheduled for regeneration: consumers require their producers to have
run first. The bundle requires `ramp_target_density`, `recovery_reference`,
`recovery_restart` and `ramp_reference` roles. The references and recovery
checkpoint can be generated by golden refresh; the ramp curve must be supplied
in its source bundle before launching refresh.

Restart comparisons use the existing cross-layout tolerances for fields and
controllers, with spatial comparison if meshes differ. They exclude
`cache_generation` and `equilibrium_generation`, which count process-local
rebuilds. Full includes all these suites; routine-extended retains the short
controller and MPI checks. Run the full ME checks for significant changes to
moving equilibrium, recovery, restart, growth or prediction, rather than every
small input-wiring edit.

Parallel suites compare serial OMP1 with serial OMP16 for OpenMP, and serial OMP1
with MPI4×OMP1 for MPI. The diverted short-transport suite additionally compares
MPI4×OMP1 with production MPI4×OMP4. Selected short transport, adaptive/source
and NeutralGamma runs carry detailed diagnostics; the long cold chains do not.
`routine-extended` includes the moving-equilibrium MPI pair. Suite relations named `openmp`,
`mpi`, `hybrid` and `all_pairs` generate layout pairs from the available layouts.
Run `list suites` to see current focused selections and their descriptions.

## Settings and builds

`settings.local.json` is the usual place for machine paths and default
selections. The quick start needs only the diverted bundle. For limited checks
or `full`, add the real limited case, `legacy_case`, under `defaults.bundles`.
`routine-extended` and `full` also need the `moving_equilibrium` bundle.
`settings.example.json` shows the case paths and an explicit `run_root`.

`run_root` holds runs and reports and defaults to `~/.cache/mhdg-regression`.
`build_root` holds newly built executables and defaults to `run_root/builds`.
Set these paths once for your machine if the defaults are unsuitable. To use a
different settings file, pass `--settings FILE` for one command or set
`MHDG_REGRESSION_SETTINGS` in the shell. For a single-case command,
`--bundle DIR` or `--build-manifest FILE` can override a saved default. A
multi-case profile uses the case-to-bundle map in `defaults.bundles`; one
`--bundle` path cannot represent both physical cases. The harness finds its
repository catalogs automatically, so ordinary commands need no catalog paths.

If no build is selected, use `check warm --build` or build reusable executables:

```bash
python -m regression_tests build routine --jobs 8
```

The command prints its `build_metadata.json`; select that file as `defaults.build`
for later checks. Builds derive the required serial/MPI/model variants from the
selection, rather than using a fixed list. A new build needs a usable compiler
environment in the shell or the optional `environment_script`. Current builds
use embedded triangular Fekete nodes. Older build manifests can still record
`positionFeketeNodesTri2D.h5` beside each executable. Adaptive sampling uses
the reference element in the solution when available. Adaptive checks also need
[HDG_postprocess](https://github.com/wave46/HDG_postprocess) importable in the
selected Python environment. Plain `doctor` and `check` select the default
`routine` profile, including its adaptive check; `doctor warm` and `check warm`
select only the focused warm suite.

## Commands and results

```bash
python -m regression_tests list cases
python -m regression_tests list workflows diverted_case
python -m regression_tests list suites
python -m regression_tests list layouts

python -m regression_tests check warm --case legacy_case
python -m regression_tests check transport_hybrid
python -m regression_tests check full
```

`run CASE WORKFLOW` executes one workflow for investigation without asserting a
regression comparison. `prepare CASE WORKFLOW` renders its inputs without
launching MHDG. Both use the workflow's default layout unless `--layout` is
supplied. A focused suite uses `check SUITE`; a profile uses `check PROFILE`.
`--diagnostics off|summary|equations|detailed` can override the selected mode
for a focused investigation. `check` requires a golden bundle by default;
`--allow-candidate` is available when deliberately validating an unpublished
candidate that already contains the selected references.

```bash
python -m regression_tests run diverted_case baseline_warm --run-id investigation-01
python -m regression_tests check neutral_wall --run-id wall-review-01
python -m regression_tests check full --run-id review-01
python -m regression_tests check full --run-id review-01 --resume
```

The `neutral_wall` suite uses `Re_n=0.99` for both diverted-case runs. It
explicitly sets `Re_n_pump=0.99` for equal recycling and `Re_n_pump=0.95`
for independent pump recycling. Both retain fixed-temperature neutral flux limiting and
relocated puff/pump, and write detailed absorption diagnostics. The suite needs
an external bundle containing both `reference_neutral_wall_absorption.h5` and
`reference_neutral_wall_absorption_pump.h5`; use `--allow-candidate` while reviewing
a new candidate bundle.

Suite/profile resume reuses completed runs only while their recorded outputs and
selected inputs still match. It reassesses the scientific checks; failed,
incomplete or changed workflows are preserved and rerun in new directories.
Resume needs the original build and cannot be combined with `--build`.

Runs live under the configured `run_root`:

```text
profiles/PROFILE/RUN_ID/profile_summary.json
suites/SUITE/CASE/RUN_ID/suite_summary.json
CASE/WORKFLOW/LAYOUT/RUN_ID/{run_plan.json,run_metadata.json,stdout.log,outputs/,...}
```

The profile summary links suite summaries; a suite summary lists every workflow,
layout and pair result. Comparison reports contain per-equation norms, mesh and
Newton evidence, failures, and the selected tolerance profile. Build metadata
records the solver revision, selected variants and artifact hashes; run metadata
records what was actually launched and the resulting output hashes. To recheck
saved evidence without launching MHDG:

```bash
python -m regression_tests compare --suite /path/to/suite_summary.json
python -m regression_tests compare /path/to/completed/run
```

A matching adaptive mesh is compared directly, including fields and gradients.
Only valid *different* meshes use deterministic interior-point interpolation via
`hdg_postprocess`, with required point coverage. Parallel mesh checks require
matching numbering and generated-mesh identity. Fixed comparisons check the
mesh, every equation in `u`, `q` and `u_tilde`, and present transport/magnetic
data. Every run checks its selected executable, runtime-file and output identity,
including model, feature switches and build provenance. Intermediate cold stages
must be valid; the final reference cannot conceal a bad earlier stage.

The numerical limits live in `tolerances.json`. The default converged Newton
limit is `2e-4`. Initialization and short race probes require a finite recorded
Newton value. The final bootstrap steady stage also enforces its configured
`tNR` and rejects output retained at the Newton iteration limit. Matching warm
states use tighter field limits than cross-layout probes. Different-mesh
adaptive sampling has separate solution and gradient limits. These are
regression limits, not a proof of physical accuracy, positivity or mesh
convergence. Enabled balance diagnostics also check
output presence, finite values, units and terminal/HDF5 agreement; selected
parallel suites compare diagnostic totals. They do not independently establish
that every physical source term is correct.

Limited and diverted transport share the same solution limits for each
workflow. The full continuation compares converged endpoints. The short
parallel check restarts at the final transport floor and takes one Newton
update. Its solution limits apply to all equations in `u`, `q` and `u_tilde`.
The profile's base limits apply to transport coefficients and magnetic data.

## External bundles and golden references

With access to the private repository and Git LFS installed, run the
following from a fresh solver clone. This checks out the data revision
selected by the solver. Keep independent data checkouts and active runs
in place when updating an older installation.

```bash
GIT_LFS_SKIP_SMUDGE=1 git submodule update --init -- regression_data
git -C regression_data lfs install --local
git -C regression_data lfs pull
git -C regression_data lfs fsck
python -m regression_tests bundle validate regression_data/bundles/legacy_case
python -m regression_tests bundle validate regression_data/bundles/diverted_case
python -m regression_tests bundle validate regression_data/bundles/moving_equilibrium
```

The moving case pins the limited bootstrap by checksum. Keep both bundles
from the same data revision. Use a separate writable directory for builds
and runs. The public installation example only needs `hdg_postprocess`.

Use `bundle readiness` on a prepared source directory to see user-supplied,
workflow-producible, optional, present and missing files. It reports producer
prerequisites but does not run them. A missing required file makes readiness fail
even if a producer is declared. `--workflow` adds that workflow's required files,
including any reference it declares.

```bash
python -m regression_tests bundle readiness diverted_case \
  --source /path/to/prepared-inputs --workflow baseline_warm
python -m regression_tests bundle create --case diverted_case \
  --source /path/to/prepared-inputs --output /path/to/candidate-bundle
python -m regression_tests bundle validate /path/to/candidate-bundle
```

Creation copies available declared source files into a candidate,
following source symlinks into physical copies. It records roles, hashes and
sizes, validates the result, and refuses to overwrite an output. A new reference
need not exist to create a base candidate; a workflow-specific readiness or
validation request will identify that missing reference. During runs, immutable
bundle inputs are symlinked into temporary directories; rendered parameter and
transport files are private run copies. Source bundles are not modified.
The moving bootstrap is an external pinned dependency rather than a copied state.

A reference change requires a separate reviewed golden action. `golden refresh`
builds the case's required variants once, runs the ordered producers in
`golden.json`, collects a candidate and runs validation suites. It records old
reference comparisons for review when possible; old agreement is not a condition
for producing a valid new reference. Refresh can be expensive. A refresh that
failed during validation after all producers succeeded may use
`golden continue WORKSPACE --rerun WORKFLOW` to rebuild and repeat selected
validation workflows after verifying saved producer and candidate evidence.
Changed recipes or producer artifacts, or an incomplete producer chain, require
a new refresh workspace.

```bash
python -m regression_tests golden refresh diverted_case \
  --bundle /path/to/source-bundle --workspace /path/to/new-refresh --jobs 8
# Review new-refresh/refresh.json and the linked suite/comparison reports.
python -m regression_tests golden publish /path/to/new-refresh \
  --output /path/to/new-golden --bundle-version 3.0.0 \
  --reason "Accepted physical or numerical change" \
  --provenance "Scientific review record"
```

Publication is a separate explicit command. It revalidates producer success,
convergence, candidate files and validation evidence, records the reason and
provenance, and refuses an existing destination. The published golden contains
physical copies of its inputs and references; it has no dependency on refresh
workspace symlinks. Update the private settings default only after reviewing
and publishing it.

Publication copies only manifest role files and a checksummed
`provenance/publication.json`. The receipt records the acceptance
reason, numerical limitations supplied in `--provenance`, source bundle identity,
solver build/revision/artifact identities, catalog hashes and passed producer
and suite summaries. It anchors the retained refresh report, candidate manifest
and build record by checksum. Full campaign logs, run plans, rendered parameters
and comparison reports remain in the refresh workspace. The published bundle
works with ordinary bundle validation and regression commands independently of
the workspace. Retain the workspace separately for detailed campaign audits.
The output can be a case directory in an independent external data repository;
it must be new and outside the refresh workspace. Publication does not create
a Git commit, upload data, or change local bundle settings.

### Add 3D references to an accepted diverted bundle

The 3D checks reuse the diverted coarse mesh and stored equilibrium. The warm
check restarts from a thermal checkpoint, converges one implicit timestep, and
compares `u`, `q`, and `u_tilde` to its golden. The cold check compares one
Newton update for each of the two models across `serial_omp1`, `mpi4_omp1`,
and `mpi4_omp4`.

The named recipe reads the accepted diverted bundle, adds the 3D parameter file
from the solver checkout, and produces only the 3D checkpoint and warm reference.
It carries the existing 2D roles and their data forward. Configure the machine
environment for Open MPI and PETSc with MUMPS for the 3D builds.

```bash
python -m regression_tests golden refresh diverted_case --recipe 3d \
  --bundle "$accepted_diverted" --workspace "$work/refresh-3d"
```

Review the two producer runs and the warm comparison in the refresh workspace.
Use the ordinary `golden publish` command with a new bundle version after
approval. Diverted bundle 6.1.0 supplies the 3D inputs for both routine profiles.

## Extending and maintaining the harness

The repository owns `cases/*.json` (physical roles and case workflow choices),
`workflows.json` (shared procedures and stages), `suites.json` (suites and
profiles), `layouts.json` (available layouts), `tolerances.json` (numerical
limits), and `golden.json` (reference producers and validation suites). Add a
feature to the nearest real case, derive a workflow where possible, then add a
focused suite and a profile selection only if it contributes distinct evidence.
Physical input values and machine paths belong in external sources/settings.
Changing scalar parameters or namelists usually needs JSON overrides, not Python.
The tutorials build from [one warm feature check](tutorials/01-warm-feature.md)
to [layout comparisons](tutorials/02-layout-comparison.md), a
[multi-workflow suite](tutorials/03-scientific-suite.md), a
[cross-case profile](tutorials/04-profile.md), and a
[real case with an input bundle](tutorials/05-real-case-bundle.md).

Production bundles use the [single-file equilibrium format](../docs/inputs/equilibrium.md#single-file-hdf5-format):
fixed equilibria have one frame; moving equilibria contain the canonical time series.
Both include psi, Bphi, Br, Bz, Jtor and psiSep on one shared rectangular R,Z grid.
Reference-bearing inputs need no COCOS declaration. Bundle validation retains support
for archived paired-file indexes using [field-series.schema.json](schemas/field-series.schema.json);
new production run preparation consumes trajectory HDF5 files.

Input-storage candidates can retain existing numerical references. Use
`check ... --allow-candidate --settings /path/to/candidate/settings.local.json`
to compare converted inputs against those unchanged goldens. A storage migration
requires reviewing those comparisons before accepting its bundle; it does not
require regenerating golden solutions.

`python -m regression_tests suggest --base develop` groups advisory checks for
changed files; it reads Git and catalogs but executes nothing. Suggestions do
not replace scientific judgment about cold convergence or diagnostic formats.
The Python harness tests use temporary fixtures and fake executables, not MHDG:

```bash
python -m pytest -q regression_tests/tests
```

Inspect external storage before any removal. `clean` only previews unless given
explicit inventoried directories **and** `--delete`; configured default bundles
and builds, unfinished work, unknown historical data and retained dependencies
are protected. Use a storage root that contains the related runs and summaries,
and run cleanup when no regression work is active:

```bash
python -m regression_tests clean /path/to/regression-data
python -m regression_tests clean /path/to/regression-data runs/CASE/WORKFLOW/LAYOUT/RUN_ID
# Only after reviewing that exact selection and its dependencies:
python -m regression_tests clean /path/to/regression-data runs/CASE/WORKFLOW/LAYOUT/RUN_ID --delete
```

The harness never cleans runs, candidates, historical goldens or builds as a side
effect of `check`, refresh or publication. External storage cleanup is an
explicit user action.

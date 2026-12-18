# Physical time stepping

Physical transients advance to a final time with fixed, prescribed or adaptive
intervals. Numerical steps are independent of magnetic-frame indices. Fixed
equilibrium can also support a plasma transient.

Adaptive stepping responds to nonlinear-solve difficulty. It does not estimate
temporal error or limit changes in equilibrium and sources; choose intervals
and an upper bound that resolve the physics of interest.

For a stationary cold start, an empty `TIME_LST` selects adaptive diffusion
continuation with five BDF1 pseudo-steps, `dt0 = 1.e-4` s and `dt_min = 1.e-6` s.
Supplying `dt0` alone retains legacy stepping in normalized units.

## Choosing and configuring a mode

| `time_mode` | Numerical intervals | Failure reduction | Growth |
| --- | --- | --- | --- |
| `'fixed'` | Configured `dt0`, shortened at the final time | Not allowed | Not allowed |
| `'prescribed'` | Next magnetic timestamp, clipped at `t_final`; needs at least two equilibrium frames | Optional subdivision | Not allowed |
| `'adaptive'` | Start at `dt0`, retain reduced intervals and optionally grow | Optional | Optional |

For example, set these entries in the existing `param.txt` blocks:

```fortran
&SWITCH_LST
  steady = .false.
  psdtime = .false.
/
&TIME_LST
  time_mode = 'fixed'
  time_units = 'seconds'
  tis = 1
  dt0 = 0.02
  t_start = 0.0
  t_final = 0.08
/
```

For a physical transient, all three modes require `steady = .false.`, `psdtime = .false.`
and BDF1 (`tis = 1`). They stop at `t_final`, even if a time-convergence
criterion is reached earlier. With `psdtime = .true.`, `adaptive` instead uses the
step budget `nts` and keeps a checkpoint at each converged diffusion. See
[Adaptive diffusion continuation](#adaptive-diffusion-continuation).

**Higher-order time stepping.** This release supports BDF2–6 only in legacy
mode. Extending `fixed` mode is relatively straightforward because uniform
steps can reuse the existing coefficients. A shortened final step would
need separate handling, such as a return to BDF1. Maintaining higher order
in `adaptive` or `prescribed` mode requires more work because the coefficients
must account for the actual spacing of previous accepted steps.

| Entry in `TIME_LST` | Requirement or default |
| --- | --- |
| `time_mode` | One of the three physical modes; omission retains legacy stepping |
| `time_units` | `'seconds'` or `'normalized'`; default `'normalized'` |
| `t_start` | Initial time for a new run; default `0`; continuation restores checkpoint time |
| `t_final` | Required and greater than `t_start` |
| `dt0` | Positive for fixed/adaptive modes; prescribed intervals come from magnetic timestamps |

Times must be finite. Moving equilibrium, time-dependent heating and control
histories must cover their sampling times. One-frame equilibrium/heating
input is fixed at any finite time. See the
[equilibrium](../inputs/equilibrium.md#time-sampling),
[heating](../inputs/heating.md#time-sampling-and-restart) and
[controls](../inputs/controls.md#controller-timing) sampling rules.

### Optional reduction, growth and prediction

Reduction, growth and prediction default to inactive. Reduction and growth
are independent; their controls and the predictor settings belong in `TIME_LST`.

| Entry | Default | Meaning |
| --- | --- | --- |
| `dt_reduce_on_failure` | `.false.` | Retry recoverable failures with half the interval; prescribed/adaptive only |
| `dt_min` | `0` | Positive minimum required for reduction |
| `dt_grow_on_easy` | `.false.` | Grow after consecutive easy steps; adaptive only |
| `dt_max` | `0` | Positive upper bound required for growth; also caps adaptive steps without growth if supplied |
| `dt_growth_factor` | `1.2` | Growth multiplier; must exceed one when growth is enabled |
| `dt_growth_easy_steps` | `2` | Consecutive qualifying comparisons required; positive integer |
| `newton_predictor` | `.false.` | Extrapolate the initial Newton guess after sufficiently smooth evolution |
| `newton_predictor_rate_limit` | `0.35` | Allowed relative change between accepted rates; finite and nonnegative when prediction is enabled |

For adaptive reduction and growth, change the example's `time_mode` to
`'adaptive'` and add:

```fortran
  dt_reduce_on_failure = .true.
  dt_min = 1.e-6
  dt_grow_on_easy = .true.
  dt_max = 0.10
```

`dt_min` and `dt_max` must be finite and nonnegative. Adaptive `dt0` must
be at least `dt_min`; a positive `dt_max` must be at least both `dt0` and
`dt_min`.

## Time units and endpoints

`time_units` applies to namelist `dt0`, `dt_min`, `dt_max`, `t_start` and
`t_final`. With `'seconds'`, inputs are normalized once during initialization.
With `'normalized'`, supply solver time units:

```math
t_{\mathrm{physical}} = t_0\widehat{t},
\qquad
\Delta t_{\mathrm{physical}} = t_0\Delta\widehat{t}.
```

The time reference $t_0$ is saved as
`/simulation_parameters/adimensionalization/time_scale`. Equilibrium,
heating and control-file timestamps are always in seconds. General terminal
time reporting and HDF5 fields such as `Final_time` remain in solver units;
see the [output time fields](restart-and-output.md#time-and-schedule-metadata).

Prescribed mode targets the next magnetic timestamp after the accepted time.
From 0.012 s with frames at 0, 0.02, 0.07 and 0.11 s and `t_final = 0.10`,
the endpoints are 0.02, 0.07 and 0.10 s. Fixed/adaptive steps may cross frame
timestamps, interpolating input at their proposed endpoints.

All physical modes shorten the last interval to reach `t_final`. A final
remainder may be shorter than `dt_min`; if it fails, it cannot be halved
below that minimum. See [restart and output](restart-and-output.md) for
continuation and saved timestep proposals.

## Failure recovery

With `dt_reduce_on_failure = .true.`, recoverable nonlinear failure restores
the last accepted mesh, plasma and controls before retrying half the interval.
Equilibrium, heating and controls are reevaluated at the new endpoint from
retained input data. Rejected trials do not become accepted output.

Existing Newton mesh-recovery triggers and budgets are tried within each
trial before temporal reduction. Newton remeshing projects the accepted
BDF state onto the new mesh, keeping it distinct from the current iterate.
Finite Newton-budget exhaustion also permits
reduction; fatal solver/backend errors terminate immediately. Halving stops
when another retry would fall below `dt_min`, or floating-point precision
cannot represent an intermediate time.

Prescribed mode retains failed endpoints during subdivision. Two failures
of 0→1 s and 0→0.5 s can produce accepted times 0.25, 0.5 and 1 s. After
reaching that frame, the next supplied frame is targeted in full. Adaptive
mode instead retains the successful reduced interval as its next proposal.
Fixed mode does not permit timestep adaptation.

The optional [adaptive mesh element cap](../numerics/adaptivity.md#element-count-limit)
uses this recovery path when exceeded during Newton.

## Timestep growth

An accepted step qualifies as easy when both its Newton iteration count and
first Newton correction are unchanged or smaller than in the preceding
comparable step. Comparisons require equal numerical intervals and clean
solves. The first clean step establishes a comparison; two qualifying
comparisons trigger growth with the defaults.

For example, `14 → 13 → 13` iterations qualify if the first correction does
not increase. Growth multiplies the proposal by
`dt_growth_factor`, capped at `dt_max`. The Newton budget is not a growth
threshold.

A changed interval starts a fresh comparison, preventing immediate regrowth
from a smaller correction caused by halving. Rejection, Newton remeshing,
scheduled time-level remeshing, predictor fallback and final clipping reset
history. A clean nonqualifying step resets the streak but becomes the next
comparison. This measures solve efficiency, without estimating temporal error.

## Optional Newton prediction

Set `newton_predictor = .true.` to extrapolate the initial guess. It works
with all three physical modes and with adaptive diffusion continuation. Prediction
requires two clean accepted intervals on the current mesh at the same diffusion. It leaves the BDF1 equations unchanged.

For each field $y$ in the conservative variables, gradients and independent
face trace, the guess uses one common weight:

```math
y_{\mathrm{guess}} = y_n + w(y_n-y_{n-1}),
\qquad
w = \min\!\left(1,\frac{h}{t_n-t_{n-1}}\right).
```

$h$ is the proposed interval. The cap limits extrapolation to one previous
accepted change when the timestep grows. Prediction is attempted only when
the two latest accepted rates change by no more than
`newton_predictor_rate_limit` (default `0.35`, or 35%):

```math
v_{\mathrm{previous}}=\frac{y_{n-1}-y_{n-2}}{t_{n-1}-t_{n-2}},
\qquad
v_{\mathrm{current}}=\frac{y_n-y_{n-1}}{t_n-t_{n-1}},
```

```math
C_y=\frac{\lVert v_{\mathrm{current}}-v_{\mathrm{previous}}\rVert}
{\max(\lVert v_{\mathrm{current}}\rVert,\lVert v_{\mathrm{previous}}\rVert)}.
```

The largest $C_y$ must satisfy the limit; if both rates vanish, $C_y=0$.
Otherwise ordinary Newton runs while history continues updating. This is a
convergence heuristic: recent smoothness does not guarantee an easy next solve.

A predicted solve needing nonlinear or mesh recovery first retries once
from the accepted plasma at the same endpoint and interval. Controls are not
advanced again, mesh-recovery budgets are not reset, and failed predicted
iterations count toward total Newton work. If the ordinary solve also fails,
reduction applies when enabled; fatal backend errors remain fatal. A fallback
cannot trigger growth.

Prediction can change finite-tolerance results and the nonlinear branch
reached. Compare runs at the same timesteps before combining it with growth.

## Implementation notes

### Growth metric

The first Newton correction is the absolute RMS conservative-variable update
divided by Newton damping, rather than an equation residual or temporal-error
estimate. Its history is [saved for continuation](restart-and-output.md#time-and-schedule-metadata).

### Predictor details

The arrays are `u` (conservative variables), `q` (gradients) and `u_hat`
(face trace, stored as `u_tilde`). Rate comparisons use Euclidean coefficient
norms separately per conservative field and array, combining gradient
components for that field. MPI sums count owned elements/faces once.

If a guessed array is nonfinite or fails existing owned-node density and
thermal-energy checks, the common weight is halved up to three times.
Optional neutral-positivity checks also apply. If no guess is admissible,
Newton uses the accepted state. BDF history `u0` is unchanged; feedback uses
accepted plasma before prediction, and boundary conditions are assembled on
every Newton iteration.

History is separate from BDF history: one preceding accepted `u/q/u_hat`
state and the preceding interval's rates. Remeshing, rejection or fallback
releases it; two new clean accepted intervals reestablish it. Reinitialization
and restart begin without predictor history. Physical-time checkpoints record settings,
not extra arrays; current input settings apply on continuation. Newton counts
and finite-tolerance results may therefore differ after restart.

## Legacy compatibility

Omitting `time_mode` retains the existing failure policy. Fixed-equilibrium
runs use step-count/convergence stopping; moving trajectories complete their
steps through `nts`, following the
[moving-frame/step rules](../inputs/equilibrium.md#legacy-time-stepping).
Reduction, growth and prediction require an explicit `time_mode`. For diffusion
continuation, select `'adaptive'`.

`tfi` remains a deprecated alias for `t_final` in explicit modes; conflicting
values are rejected. Without `time_mode`, it produces a warning and does not
enforce a final time. Supplying `t_final` or nonzero `t_start` without an
explicit mode is rejected.

## Adaptive diffusion continuation

With `psdtime = .true.`, `steady = .false.` and a stationary equilibrium, set
`time_mode = 'adaptive'` in `TIME_LST`. Use BDF1 (`tis = 1`), a positive
`nts`, and `0 < dt_min <= dt0`. Set `dt_grow_on_easy = .true.` and `dt_max`
to enable the same easy-step growth rule as physical adaptive stepping.
In this mode, omitting `diffred` from `SWITCH_LST` selects an initial
diffusion multiplier of 0.5.
Set `newton_predictor = .true.` to extrapolate within a diffusion stage. Each new
diffusion target, including a backed-off target, starts with fresh predictor history.

An admissible, finite Newton update can advance a pseudo-step at the iteration
limit (`nrp`) even when it misses `tNR`. Its update error must be at or below
`div`. The step uses the current timestep and does not count toward easy-step
growth. The separate pseudo-time tolerance `tTM` determines when to reduce
diffusion.

1. For divergence, inadmissibility or excessive oscillations, Newton uses the configured refinement budgets first.
   After a recoverable failure, the solver retries the same target from the
   last converged diffusion's fields, mesh, BDF history and pseudo-time clock.
   It discards intervening pseudo-steps and halves the **starting timestep of
   that attempt**, down to `dt_min`. For example, suppose `D = 5` converged at
   `t = 1000 s`. If an attempt at `D = 2.5` starts with `0.9 s`, grows to
   `1.8 s` and fails, its retry takes a first step from `1000 s` to `1000.45 s`.
   Before the first diffusion converges, retries start from the last accepted
   pseudo-step and halve the failed interval.
2. The solver tries a smaller diffusion cut when an attempt that **started at
   `dt_min`** fails, or when two consecutive replays stall at the same target.
   The first failed attempt with accepted steps establishes the reference. On
   subsequent failures, either 5% more accepted pseudo-time from the checkpoint
   or a 5% drop in the best accepted time residual resets the stall count.
   Each metric keeps its reference until it improves by 5%, so smaller gains
   can accumulate. The log reports elapsed pseudo-time and the minimum time
   residual over the completed steps of each failed attempt that advanced.
   Changing diffusion starts a fresh comparison. At the smallest permitted
   diffusion cut, timestep recovery continues down to `dt_min`.

   On backoff the solver restores the timestep proposal saved at the last
   converged diffusion. It halves
   the fractional cut `s = 1 - diffred` and retries at `D_last * (1 - s)`.
   For example, from `D_last = 0.288` and `diffred = 0.8`, the first target
   is 0.2304 and the first backed-off target is 0.2592.
3. The smaller cut carries forward. After two consecutive stages converge
   without timestep rejection or remeshing, the next cut grows by 25%,
   capped at the configured `1 - diffred`. The `SWITCH_LST` input
   `diffred_min_decrement` defaults to the smaller of 0.01 and `1 - diffred`.
   The largest effective multiplier on retry is `1 - diffred_min_decrement`.
   With `diffred = 0.8` and the default floor, the multiplier can range from
   0.8 to 0.99. Setting the floor to 0.005 raises the upper limit to 0.995.
   Failure at that cut and `dt_min` stops the run. A failure at the initial
   diffusion can only use timestep recovery until the first stage converges.

`nts` counts completed pseudo-steps across stages, including steps subsequently
discarded by stage rollback. A final output marked `_partial` reached the step
budget before steady convergence. The continuation checkpoint lives in memory.
On relaunch, a saved solution seeds a new continuation with the input diffusion,
`dt0` and `diffred`. The example in `test/param_diffred.txt` shows the settings.

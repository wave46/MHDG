# Source schedules and density feedback

Prescribe gas puffing, effective charge and the first impurity concentration
as functions of time, or use density feedback to adjust puff, recycling or
impurity concentration. With an explicit `time_mode`, these controls work
with fixed or moving magnetic equilibrium.

## Configuration

Choose the control arrangement with `target_variable` in `SWITCH_LST`:

| `target_variable` | Puff | Recycling | First impurity concentration, when radiation is enabled |
| --- | --- | --- | --- |
| `0` | Constant or prescribed | Configured value | Constant or prescribed |
| `1` | Density feedback | Configured value | Constant or prescribed |
| `2` | Constant or prescribed | Density feedback | Constant or prescribed |
| `3` | Density feedback | Configured value | X-point-region density feedback (XPR) |

**Moving equilibrium does not require control schedules.** With explicit
`time_mode`, leave a schedule path empty to use its configured constant
where allowed below. Feedback overrides schedules for quantities it controls.

| Quantity | Constant setting | Schedule path | Can use a constant? |
| --- | --- | --- | --- |
| Puff | `puff` | `puff_path` | Yes for `0,2`; feedback for `1,3` |
| Effective charge | `Zeff` | `zeff_path` | Yes for every selection |
| Recycling | `Re` | None | Yes for `0,1,3`; feedback for `2` |
| Pump recycling | `Re_pump` | None | Always; separate from recycling feedback |
| First impurity concentration | `impurity_concentrations(1)` | `impurity_concentration_path` | Yes for `0,1,2`; XPR feedback for `3` |
| Other impurity concentrations | `impurity_concentrations(2:)` | None | Always |

In `param.txt`, constants belong in `PHYS_LST` and paths in `INPUT_LST`.
The exception is impurity configuration: concentrations and their schedule
path belong in `IMPURITY_RADIATION_LST`, selected by `impurity_model_path`.
Concentrations are fractions of electron density, used when impurity radiation
is enabled. See the [sample impurity namelist](../../test/impurity_model.nml).

Feedback targets have no constant-value namelist alternative:

| Target path in `INPUT_LST` | Required when | Otherwise |
| --- | --- | --- |
| `target_density_path` | `target_variable = 1,2,3` | Unused; can be omitted |
| `target_density_xpr_path` | `target_variable = 3` and impurity radiation is enabled | Unused; can be omitted |

Targets use the [two-way chord convention](#density-target-convention).
Paths are relative to the working directory unless absolute. Runs without
`time_mode` retain the
[legacy file requirements](#implementation-and-legacy-compatibility).

### Feedback gains

The [feedback equation](#feedback-update) adds proportional, integral and
derivative contributions to the current actuator value. Set its gains in
`PHYS_LST`:

| Contribution | Puff or recycling feedback | XPR impurity feedback |
| --- | --- | --- |
| $K_p$ (proportional) | `feedback_propotional_gain` | `feedback_propotional_gain_xpr` |
| $K_i$ (integral) | `feedback_integral_gain` | `feedback_integral_gain_xpr` |
| $K_d$ ([derivative](#derivative-timing)) | `feedback_derivative_gain` | `feedback_derivative_gain_xpr` |

The spelling `propotional` is part of the input format. Gains use dimensional
density errors and seconds; choose their values for the actuator's units and
scale. Puff feedback (`target_variable = 1` or `3`) defaults to $K_p=100$,
$K_i=0$ and $K_d=12$. Recycling feedback (`target_variable = 2`) and XPR
feedback default to zero gains. Set the gains for each actuator you want to use.

### Optional chord-density reporting

This optional LCFS report is available in 2D and defaults off. For 3D
feedback, define the chord in the [target file](#density-target-convention).
To enable the 2D report, add these settings to the existing blocks.

```fortran
&INPUT_LST
  density_chord = 0.0, 0.0, 10.0, 0.0 ! R1,Z1,R2,Z2 [m]; illustrative midplane chord
/
&UTILS_LST
  line_integrated_density_diagnostics = .true.
/
```

Omit `density_chord` for a horizontal chord at $Z=0$ from the global minimum
to maximum mesh radius. Set the endpoints explicitly if the midplane misses
the plasma or crosses a hole in the mesh inside the LCFS. Reporting uses
`density_chord` independently of feedback's HDF5 chord. Different chords produce
one warning when feedback loads its target. Reporting also works with balances off.

The report prints the full one-way line integral including SOL [m⁻²], that
integral divided by the in-mesh chord length [m⁻³], and the same integral divided
by the inside-LCFS chord length [m⁻³]. Neither normalization is a volume average.
Lengths use geometric intersections; density uses the feedback's 1000-point
sampling convention with one MPI owner per sample. A 2D rectangular-grid
equilibrium and mesh coverage of the inside-LCFS chord are required.

Like balance diagnostics, reporting samples each Newton assembly before its
update. The latest assembled snapshot is saved under `/diagnostics/density_chord` as
`measurement_time_seconds`, `endpoints_m` (R1,Z1,R2,Z2), `full_integral_m-2`,
`mesh_length_m` and `lcfs_length_m`. Feedback and legacy `physics/n_li` are unchanged.

## HDF5 format

Normally, supply **separate files**, for example `puff_path = 'puff.h5'` and
`zeff_path = 'zeff.h5'`. Each needs `/time` and the dataset selected by its path:

| Path | Value dataset | Quantity and units |
| --- | --- | --- |
| `puff_path` | `/puff` | Puff rate in particles/s, in the same convention as `PHYS_LST`'s `puff` |
| `zeff_path` | `/zeff` | Effective charge $Z_{\mathrm{eff}}$, dimensionless |
| `impurity_concentration_path` | `/impurity_concentration` | First impurity's fraction of electron density, dimensionless |
| `target_density_path` or `target_density_xpr_path` | `/target_density` | Two-way chord-integrated density target in m⁻² |

`/time` contains physical timestamps in seconds. Both arrays have shape
`(nt,)` in Python/HDF5 notation, with matching lengths and at least two
samples, even for a constant curve. All datasets are at the file root.

**Shared files are supported:** point several paths to one file containing
their value datasets and a common `/time` vector. Both density-target paths
read `/target_density` and the chord fields below: different targets or
chords require separate files.

Density-target files additionally require the measurement chord:

| Dataset | Shape | Quantity and units |
| --- | --- | --- |
| `/x_lower` | Scalar | First endpoint's radial coordinate in metres |
| `/x_upper` | Scalar | Second endpoint's radial coordinate in metres |
| `/y_lower` | Scalar | First endpoint's vertical coordinate in metres |
| `/y_upper` | Scalar | Second endpoint's vertical coordinate in metres |
| `/phi` | Scalar | Optional in 3D. Fixed toroidal angle in radians, default 0 |

All values and chord coordinates must be finite; timestamps must be finite
and strictly increasing. Lengths are inferred; legacy `*_dimension` inputs
do not set array sizes. Full `.h5` filenames and legacy stems are accepted.
File timestamps remain in seconds regardless of the namelist's `time_units`.
A requested file with missing or unreadable required datasets stops the run;
omitting an optional schedule path is the way to retain its configured constant.

Separate files may use independent timestamps, unrelated to magnetic or
heating input. Sampling is linear, including exact endpoints. Cover startup,
continuation and subsequent requested times; there is
[no extrapolation beyond endpoint tolerance](equilibrium.md#time-sampling).

## Density-target convention

In 3D, set `/phi` separately in each target file to place the main and XPR
chords in the desired poloidal planes. If a file omits `/phi`, the solver
warns once when loading the curve and uses zero radians for that chord.
An unreadable or nonfinite angle stops the run. Angles wrap over the modeled
span `tmax`, so `phi = tmax` selects the plane at zero. At an interface the
solver uses the sector starting at that angle. Within a sector it evaluates
the toroidal density polynomial at the requested angle. The 2D file format
is unchanged.

Supply a **two-way chord-integrated density signal**, as in a double-pass
experimental measurement. The controller divides this supplied signal by two
before comparing it with the simulated one-way ion-density integral:

```math
r(t) = \frac{N_{\mathrm{target,file}}(t)}{2},
\qquad
y(t) \simeq \int_{\mathrm{chord}} n_i(R,Z,t)\,\mathrm{d}\ell,
\qquad
e = r-y.
```

Here $n_i$ is the evolved ion density and $r,y$ are in m⁻². The chord is the
straight segment between the supplied endpoints. Double a one-way target
before storing it in `/target_density`. This convention applies to both
target files; revisiting it remains open for a future controller refactor.

## Controller timing

Before each attempted timestep, prescribed sources and targets are sampled
at the proposed endpoint $t+h$, where $t$ is the accepted plasma time and
$h$ is the proposed interval in seconds. Feedback uses the accepted plasma
at $t$, giving error $e=r(t+h)-y(t)$.

Startup and continuation sample prescribed values at the accepted time.
Feedback-controlled actuators and their restored histories are retained
until a timestep is attempted.

Rejected steps restore actuators, integral accumulators, previous errors and
derivative histories with the accepted solution. Retries evaluate the new
endpoint without accumulating rejected feedback updates.

### Feedback update

Each controller adds its contributions to the current actuator value $a$:

```math
a_{\mathrm{trial}} = a + K_p e + K_i I + D,
\qquad
a_{\mathrm{new}} = \max(a_{\mathrm{trial}},0).
```

$I$ is the stored integral accumulator and $D$ is the derivative contribution
defined below. Actuators have a lower bound of zero; the controller imposes
no upper bound. Integral back-calculation handles lower saturation. When the
new actuator is positive, the integral also accumulates $e h$. Changing the
timestep does not rescale the accumulated history.

## Derivative timing

The target increment spans the upcoming interval $h$, while the measured
density increment spans the preceding accepted interval. If the previous
controller evaluation stored target $r_{\mathrm{prev}}$, measurement
$y_{\mathrm{prev}}$ and measurement time $t_{\mathrm{prev}}$, the derivative
contribution is

```math
D = K_d\left[
\frac{r(t+h)-r_{\mathrm{prev}}}{h}
-\frac{y(t)-y_{\mathrm{prev}}}{t-t_{\mathrm{prev}}}
\right].
```

Separate intervals avoid artificial derivative spikes when the timestep
changes; equal intervals recover the error-difference formula. The first
derivative is zero. Puff and recycling use the density-channel history;
XPR has a separate history. Legacy controllers use the same derivative timing.

## Restart and saved history

Checkpoints preserve the actuator values controlled by feedback and each
channel's integral, previous error and derivative history. General
continuation rules are in the [restart guide](../simulation/restart-and-output.md).

Each solution file, including the initial state, records the configured
chord for each active feedback channel under `/simulation_parameters/physics`.
The main channel uses `feedback_chord` and the XPR channel uses
`feedback_chord_xpr`. Each group contains the following geometry.

| Dataset | Meaning |
| --- | --- |
| `endpoints_m` | Four coordinates in metres, ordered $R_1,Z_1,R_2,Z_2$ |
| `phi_rad` | 3D only. Input angle in radians before periodic wrapping, or zero when omitted |

On restart the target files define the chords. Older solutions without
these groups remain usable. Keep the geometry unchanged across a continuation
to avoid a spurious derivative when the measurement location changes.

Derivative records are stored under
`/simulation_parameters/physics/feedback_derivative` and, for the XPR channel,
`/simulation_parameters/physics/feedback_derivative_xpr`:

| Dataset within each record | Meaning |
| --- | --- |
| `initialized` | Whether a preceding measurement is available |
| `target` | Previously sampled target, after division by two |
| `measurement` | Previously measured one-way ion-density integral |
| `measurement_time_seconds` | Physical time of that measurement |

Older checkpoints reconstruct the preceding target from the current curve
at checkpoint time, the measurement as that target minus the saved previous
error, and its time as checkpoint time minus the saved last timestep. Keep
the target history unchanged over that interval. Without usable timestep
metadata, the first derivative is zero; actuator and integral history are
retained. Startup reports either action.

## Implementation and legacy compatibility

Curves and chords are cached in dimensional units until shutdown. Keep files
unchanged during a run: only a changed path reloads a curve. Mesh adaptation
retains curves and evaluates density on the current mesh.

The solver samples 1000 points along the chord. Each point uses the nearest
node of its containing poloidal triangle. On a shared edge, the triangle
with the lowest global element number supplies the density, as in serial.
MPI ranks combine the samples before trapezoidal integration so intervals
crossing a partition boundary retain both endpoints. Outside-mesh samples
contribute zero. The length conversion uses a fixed reference of
1.901 × 10⁻³ m. Revisit this factor if the physical normalization changes.

The stored integral receives a back-calculation increment
$\gamma(a_{\mathrm{new}}-a_{\mathrm{trial}})$, with $\gamma=0.01$ for puff and
$\gamma=0.1$ for recycling and impurity concentration, before the conditional
$e h$ increment above.

Without `time_mode`, source updates and the controller clock remain tied to
moving magnetic frames. For stored 3D field grids, empty schedule paths
retain the configured constants. Other legacy runs require files for
active schedules. Both paths require a target file for each active
feedback channel.

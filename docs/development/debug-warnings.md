# Retained debug build warnings

## 2D MPI with PETSc

The December 21 GNU Fortran 9.4.0 debug build of `NGammaTiTeNeutral`
reported 96 real comparisons on 87 lines. Of these, 42 warnings came
from checks involving unset input values. [Exact comparisons](real-comparisons.md)
also distinguish zero loads, full recycling and identical cached inputs.
Changing these to tolerance tests could discard a small imposed source
or reuse a solution on a changed grid.

Four other warnings remain in this configuration. The shared arguments
`phi`, `delta` and `q_cyl` are used in other configurations.
GNU Fortran reports `active_balance_equations` as unused in the parent
module. The balance output and reporting submodules use it.

## Earlier multi-configuration review

The earlier December 2026 review counted 60 exact comparisons and two shared
dummy arguments, once per source site. It covered GNU Fortran 9.4.0
debug builds of 2D NGammaTiTeNeutral (serial and MPI) and
NGammaTiTeNeutralGamma (serial), including the focused neutral-source test.

The counts refer to the [reviewed revision](https://github.com/wave46/MHDG/tree/ee779840f3f3601e0fa55def0d396b73d7035bca).
Links point to the corresponding current code where it still exists.
The pump reflection default is now independent of wall reflection,
and omitted diagnostic chords now use the mesh radial extent at $Z=0$.
See [wall recycling](../models/wall-recycling.md) and
[chord reporting](../inputs/controls.md#optional-chord-density-reporting).

[Exact comparisons](real-comparisons.md) enforce input or mathematical
conditions and prevent reuse of stale data or loss of small nonzero loads.
Other build configurations use the two dummy arguments.

| Source | Diagnostics | Purpose |
| --- | ---: | --- |
| [Rectangular grid matching](../../src/InOut/rectangular_series_io.f90#L184) and [rectangularity](../../src/InOut/rectangular_series_io.f90#L263) | 4 | Require identical stored R and Z axes and check each row and column of a rectangular input against them. |
| [Equilibrium current frames](../../src/Models/equilibrium_series.f90#L393) | 1 | Reuse the initial grid only when later frames supply identical axes. |
| [Time stepping](../../src/HDG/time_stepping.f90#L59) | 1 | Recognize the clipped final endpoint, which may take a shortened step below the usual minimum. |
| [Heating cache](../../src/Models/external_heating.f90#L52) | 1 | Reuse the heating sample at the identical requested time. |
| [Heating split](../../src/InOut/read_input.f90#L360) and former pump recycling fallback | 2 | Omission selected the default heating split or inherited pump value. |
| [Chord presence and completeness](../../src/InOut/read_input.f90#L522), former required-chord check and [stored chord](../../src/InOut/read_input.f90#L638) | 4 | Distinguish an omitted chord, a partial specification and a supplied diagnostic chord using the exact unset value. The NaN chord fixture reached its input diagnostic. |
| [Residual tolerance floor](../../src/InOut/read_input.f90#L552) and [adaptive continuation controls](../../src/InOut/read_input.f90#L1331) | 4 | Reject the exact both-zero tolerance pair, require a fractional reduction that changes floating-point one, and recognize the exact unset decrement. |
| [Final-time presence](../../src/InOut/read_input.f90#L1298), [alias checks](../../src/InOut/read_input.f90#L1303), [legacy time](../../src/InOut/read_input.f90#L1315) and [adaptive and physical time](../../src/InOut/read_input.f90#L1327) | 9 | Detect omitted values, require exact agreement between supplied aliases, reject nonzero start time for legacy and diffusion-continuation modes, and choose the applicable final-time default or diagnostic. |
| [Anisotropy cap](../../src/Adaptivity/adaptivity_alignment.f90#L188) and [transfer limiter](../../src/Adaptivity/adaptivity_transfer_limiter.f90#L67) | 2 | Unit cap selects the identity shape. Unit `theta` leaves the transferred state unrestricted. |
| [Coordinate translations](../../src/Adaptivity/adaptivity_common.f90#L668), [inverse translation](../../src/Adaptivity/adaptivity_common.f90#L689), [origin guard](../../src/Adaptivity/adaptivity_common.f90#L726) and [startup boundary matching](../../src/Adaptivity/field_repair/startup_field_repair.f90#L65) | 4 | Skip exactly zero translations and retain translations for every nonzero offset. |
| [Bohm projection](../../src/Models/bohm_boundary.f90#L74) and [inactive wall loads](../../src/HDG/hdg_ComputeJacobian.f90#L2144), [pump assembly](../../src/HDG/hdg_ComputeJacobian.f90#L2312) | 4 | The tangential Bohm case has zero normal projection. Skip zero wall loads and keep every nonzero contribution. |
| [Full recycling flux](../../src/Models/NGammaTiTe/physics.f90#L968) and [its Jacobian](../../src/Models/NGammaTiTe/physics.f90#L981) | 2 | Full recycling gives exactly zero absorption. The flux and its derivative return before evaluating temperature. |
| [Absolute-value derivative](../../src/Models/NGammaTiTe/physics.f90#L785), [stabilization derivatives](../../src/Models/NGammaTiTe/physics_stabilization.f90#L112) and [zero tangent row](../../src/HDG/hdg_Stabilization.f90#L15) | 6 | Use the exact degenerate, cusp and inactive branches and skip rows with all coefficients zero. |
| [Newton update exchange](../../src/Utils/Main_utils.f90#L853) and [relaxation](../../src/Utils/Main_utils.f90#L942) | 2 | Unit damping takes the full step and bypasses the damped exchange. |
| [Transport history settings](../../src/Models/NGammaTiTe/transport_1d/transport_models_1d.f90#L265) and [stored radial grid](../../src/Models/NGammaTiTe/transport_1d/transport_models_1d_update.f90#L24) | 8 | Changes to relaxation, stored band settings or the radial grid invalidate transport history. |
| [Flux span](../../src/Models/NGammaTiTe/transport_1d/transport_models_1d_common.f90#L27), [band transition sentinel](../../src/Models/NGammaTiTe/transport_1d/transport_models_1d_config.f90#L219) and [diagonal transport](../../src/Models/NGammaTiTe/transport_1d/transport_models_1d_runtime.f90#L130) | 4 | Reject a zero denominator, recognize the exact unset transition width, and skip an unchanged diagonal coefficient. |
| [Shared Bohm argument](../../src/HDG/hdg_BC.f90#L1487) and [shared diffusion argument](../../src/Models/NGammaTiTe/physics.f90#L1339) | 2 | `delta` is used in the non-temperature Bohm branch. `q_cyl` is used by k diffusion. |
| [Neutral-source fixture](../../unit_tests/fortran/test_neutral_source.f90#L185) | 2 | Particle source rows and affine terms are exact opposites by construction. |

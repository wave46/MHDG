# Retained debug build warnings

These warnings were reviewed in the December 2026 2D
NGammaTiTeNeutral serial/MPI and NGammaTiTeNeutralGamma serial builds with
GNU Fortran 9.4.0, including the focused neutral-source check. Each diagnostic
is counted once per source site. The inventory includes 60 exact comparisons
and two shared dummy arguments. See the
[earlier review](real-comparisons.md) for additional detail on the original
comparison sites.

The `-Wcompare-reals` diagnostics follow from exact input contracts,
mathematical branches and cache or assembly guards. For the input contracts
and mathematical branches, exactness is required by the intended behavior.
For optional guards such as cache reuse and zero-load assembly, exactness
preserves the guard's intended behavior and avoids skipping a small nonzero
contribution. The two unused-dummy diagnostics come from calls shared with
configurations that use those inputs. The table records the reason for
retaining each group.

| Source | Diagnostics | Purpose |
| --- | ---: | --- |
| [Rectangular grid matching](../../src/InOut/rectangular_series_io.f90#L184) and [rectangularity](../../src/InOut/rectangular_series_io.f90#L263) | 4 | Require identical stored R and Z axes and check each row and column of a rectangular input against them. |
| [Equilibrium current frames](../../src/Models/equilibrium_series.f90#L393) | 1 | Reuse the initial grid only when later frames supply identical axes. |
| [Time stepping](../../src/HDG/time_stepping.f90#L59) | 1 | Recognize the clipped final endpoint, which may take a shortened step below the usual minimum. |
| [Heating cache](../../src/Models/external_heating.f90#L52) | 1 | Reuse the heating sample at the identical requested time. |
| [Heating split](../../src/InOut/read_input.f90#L396) and [pump recycling](../../src/InOut/read_input.f90#L428) | 2 | Detect omission and select the default heating split or inherited recycling value. |
| [Chord presence and completeness](../../src/InOut/read_input.f90#L552), [required chord](../../src/InOut/read_input.f90#L562) and [stored chord](../../src/InOut/read_input.f90#L669) | 4 | Distinguish an omitted chord, a partial specification and a supplied diagnostic chord using the exact unset value. The NaN chord fixture reached its input diagnostic. |
| [Residual tolerance floor](../../src/InOut/read_input.f90#L586) and [adaptive continuation controls](../../src/InOut/read_input.f90#L1353) | 4 | Reject the exact both-zero tolerance pair, require a fractional reduction that changes floating-point one, and recognize the exact unset decrement. |
| [Final-time presence](../../src/InOut/read_input.f90#L1320), [alias checks](../../src/InOut/read_input.f90#L1325), [legacy time](../../src/InOut/read_input.f90#L1337) and [adaptive and physical time](../../src/InOut/read_input.f90#L1349) | 9 | Detect omitted values, require exact agreement between supplied aliases, reject nonzero start time for legacy and diffusion-continuation modes, and choose the applicable final-time default or diagnostic. |
| [Anisotropy cap](../../src/Adaptivity/adaptivity_alignment.f90#L125) and [transfer limiter](../../src/Adaptivity/adaptivity_transfer_limiter.f90#L67) | 2 | Unit cap selects the identity shape. Unit `theta` leaves the transferred state unrestricted. |
| [Coordinate translations](../../src/Adaptivity/adaptivity_common.f90#L589), [inverse translation](../../src/Adaptivity/adaptivity_common.f90#L610), [origin guard](../../src/Adaptivity/adaptivity_common.f90#L647) and [startup boundary matching](../../src/Adaptivity/field_repair/startup_field_repair.f90#L65) | 4 | Skip exactly zero translations and retain translations for every nonzero offset. |
| [Bohm projection](../../src/Models/bohm_boundary.f90#L69) and [inactive wall loads](../../src/HDG/hdg_ComputeJacobian.f90#L1710), [pump assembly](../../src/HDG/hdg_ComputeJacobian.f90#L1867) | 4 | The tangential Bohm case has zero normal projection. Skip zero wall loads and keep every nonzero contribution. |
| [Full recycling flux](../../src/Models/NGammaTiTe/physics.f90#L1017) and [its Jacobian](../../src/Models/NGammaTiTe/physics.f90#L1030) | 2 | Full recycling gives exactly zero absorption. The flux and its derivative return before evaluating temperature. |
| [Absolute-value derivative](../../src/Models/NGammaTiTe/physics.f90#L834), [stabilization derivatives](../../src/Models/NGammaTiTe/physics_stabilization.f90#L111) and [zero tangent row](../../src/HDG/hdg_Stabilization.f90#L15) | 6 | Use the exact degenerate, cusp and inactive branches and skip rows with all coefficients zero. |
| [Newton update exchange](../../src/Utils/Main_utils.f90#L867) and [relaxation](../../src/Utils/Main_utils.f90#L956) | 2 | Unit damping takes the full step and bypasses the damped exchange. |
| [Transport history settings](../../src/Models/NGammaTiTe/transport_1d/transport_models_1d.f90#L258) and [stored radial grid](../../src/Models/NGammaTiTe/transport_1d/transport_models_1d_update.f90#L24) | 8 | Changes to relaxation, stored band settings or the radial grid invalidate transport history. |
| [Flux span](../../src/Models/NGammaTiTe/transport_1d/transport_models_1d_common.f90#L27), [band transition sentinel](../../src/Models/NGammaTiTe/transport_1d/transport_models_1d_config.f90#L219) and [diagonal transport](../../src/Models/NGammaTiTe/transport_1d/transport_models_1d_runtime.f90#L106) | 4 | Reject a zero denominator, recognize the exact unset transition width, and skip an unchanged diagonal coefficient. |
| [Shared Bohm argument](../../src/HDG/hdg_BC.f90#L1445) and [shared diffusion argument](../../src/Models/NGammaTiTe/physics.f90#L1412) | 2 | `delta` is used in the non-temperature Bohm branch. `q_cyl` is used by k diffusion. |
| [Neutral-source fixture](../../unit_tests/fortran/test_neutral_source.f90#L185) | 2 | Particle source rows and affine terms are exact opposites by construction. |

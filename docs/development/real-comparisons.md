# Intentional exact real comparisons

[GNU Fortran](https://gcc.gnu.org/onlinedocs/gcc-9.4.0/gfortran/Error-and-Warning-Options.html)
enables `-Wcompare-reals` with `-Wextra`. Keep the diagnostic enabled.

## Review policy

For each new or changed comparison, check what equality means. Exact
sentinels, endpoint tests and cache keys serve different purposes.
For independently computed approximations, choose a tolerance with a
justified scale. Avoid arbitrary epsilon tests or warning suppression.

## Reviewed comparisons

The original 2D NGammaTiTeNeutral and NGammaTiTeNeutralGamma review
counted 21 comparisons, including multiple operators on a single line.
The table groups them by purpose and links to their current locations.
See also the [broader debug-build review](debug-warnings.md).

| IDs | Comparison | Why exact equality matters |
| --- | --- | --- |
| 1–5 | [Grid axes](../../src/InOut/rectangular_series_io.f90#L184), [rectangularity](../../src/InOut/rectangular_series_io.f90#L263) and [current frames](../../src/Models/equilibrium_series.f90#L393) | The reader reuses the initial axes. Approximate matching could place data on a different grid or discard variations across rows and columns. |
| 6 | [Final time](../../src/HDG/time_stepping.f90#L59) | Clipping selects the stored endpoint exactly. Only that endpoint permits a last step below `dt_min`. |
| 7 | [Heating cache](../../src/Models/external_heating.f90#L52) | A tolerance could reuse heating from a different time. Removing the cache would require resampling. |
| 8 | [Heating split](../../src/InOut/read_input.f90#L360) | Only the unset sentinel requests the split from `heating_equation`. |
| 9 | [Neutral diffusion](../../src/InOut/read_input.f90#L412) | The default minimum depends on whether the maximum was supplied. |
| 10–13 | [Final-time presence](../../src/InOut/read_input.f90#L1298), [alias presence](../../src/InOut/read_input.f90#L1303) and [agreement](../../src/InOut/read_input.f90#L1305) | Reject unused inputs, preserve alias-only requests and reject conflicting `tfi` and `t_final` values. |
| 14–16 | [Legacy start](../../src/InOut/read_input.f90#L1315), [legacy end](../../src/InOut/read_input.f90#L1318) and [physical end](../../src/InOut/read_input.f90#L1345) | Legacy time starts at zero. Only the exact unset sentinel selects the legacy end default or signals a missing required physical end time. |
| 17–18 | [Neutral absorption](../../src/Models/NGammaTiTe/physics.f90#L968) and [its Jacobian](../../src/Models/NGammaTiTe/physics.f90#L981) | Full reflection gives zero loss and derivative. Every smaller coefficient allows absorption. |
| 19–21 | [Wall source loads](../../src/HDG/hdg_ComputeJacobian.f90#L2144) and [pump assembly](../../src/HDG/hdg_ComputeJacobian.f90#L2312) | Skip assembly only when the relevant loads vanish. Keep arbitrarily small nonzero contributions. |

## Contract changes needing separate discussion

Changing grid tolerances, alias agreement, endpoint selection or cache
semantics requires an explicit contract and focused tests.

## Replacing equality with an inequality

For a nonnegative quantity, `x <= 0` and `x == 0` are equivalent on valid
inputs. The wall source paths do not guarantee this for every load.
Even a nonnegative physical strength can produce signed nodal terms through
the basis functions. Keep the zero-load tests exact to avoid silently
discarding negative contributions.

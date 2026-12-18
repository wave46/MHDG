# Changing the physics

To isolate an effect, restart from the same converged state in a new
directory for each comparison. Edit the existing namelist groups in
`param.txt`. Check the integrated particle and power balances as well as
the upstream density and divertor temperatures.

## Add a heat or particle source

For a localized source, the following group deposits nominal powers of
10 kW in ions and 5 kW in electrons. The centre is 0.1 m outward from
the magnetic axis. The widths are 1/e distances in metres.

```fortran
&GAUSSIAN_SOURCE_LST
    dr = 0.1, dz = 0.0, sigmar = 0.25, sigmaz = 0.30
    ion_power = 10000, electron_power = 5000
/
```

Set `neutral_particle_rate` in particles/s to inject neutrals with the
same shape. Use another group for a different position or width.
A source extending beyond the mesh deposits less than its nominal total.
See [Gaussian sources](../docs/inputs/gaussian-sources.md).

For a measured or calculated power-density profile, set
`external_heating = .true.` in `SWITCH_LST` and
`external_heating_from_grid = .true.`, `external_heating_path = 'heating.h5'`
in `INPUT_LST`. Supply [ion and electron deposition](../docs/inputs/heating.md)
in W/m³. Imported heating adds to other sources. Check for double counting
if the same power is already represented by a Gaussian.

## Change gas injection and recycling

In `PHYS_LST`, `puff` is the total injection in particles/s. At the wall,
`Re` controls ion recycling and `Re_n` controls neutral reflection.
The corresponding pump settings are `Re_pump` and `Re_n_pump`.
Increasing a coefficient to unity removes the associated particle loss.
Recheck the net loss and density before reusing a puff rate from a less
reflecting wall. See [wall recycling](../docs/models/wall-recycling.md).

## Control density during a discharge

The [moving example](diverted/param_moving.txt) keeps the puff at
4 × 10¹⁹ particles/s. To follow a measured density history instead,
choose which quantity the solver adjusts at each physical timestep.
Set `target_variable` in `SWITCH_LST`.

| Value | What changes | What you supply in `INPUT_LST` |
| --- | --- | --- |
| `0` | No feedback. Use a constant puff or a prescribed rate. | Leave `puff_path` empty for constant puff, or supply a puff history. |
| `1` | Adjust the gas puff to track the main density chord. | `target_density_path` |
| `2` | Adjust wall recycling `Re`. Pump recycling stays fixed. | `target_density_path` and optionally `puff_path` |
| `3` | Adjust puff on the main chord and, with impurity radiation enabled, the first impurity concentration on an X-point region (XPR) chord. | `target_density_path` and, for the impurity controller, `target_density_xpr_path` |

For puff feedback, start from the steady solution and keep its puff as the
initial rate. Change these entries in the existing groups of the moving input.

```fortran
&SWITCH_LST
    target_variable = 1
/
&INPUT_LST
    target_density_path = 'target_density.h5'
/
```

Supply your own [density target and chord](../docs/inputs/controls.md#density-target-convention).
The example ZIP contains no targets. Each HDF5 target needs the chord
endpoints in metres, `/time` in seconds and `/target_density` in m⁻²
integrated over **both passes** of the chord. Cover the full simulation
interval with at least two samples, even for a constant target.

Set the [feedback gains](../docs/inputs/controls.md#feedback-gains) in
`PHYS_LST`. Puff feedback defaults to `feedback_propotional_gain = 100`,
`feedback_integral_gain = 0` and `feedback_derivative_gain = 12`.
Keep the spelling `propotional` in the input. Recycling and XPR gains
default to zero. Choose gains for the much smaller changes in a recycling
or impurity fraction, using the `_xpr` suffix for the second controller.
Compare the measured and requested densities together with the puff,
recycling or impurity fraction at each accepted step.

## Limit neutral flux

In `PHYS_LST`, the thermal neutral model uses
`neutral_flux_limiter_mode = 'lagged_flux_limiter'`. With
`neutral_flux_limiter_tn_source = 'ti'` and
`neutral_flux_limiter_tn_eV = 5.0`, the temperature used for the cap
follows the local ion temperature down to 5 eV. With `'fixed'` the
same input prescribes a constant temperature. Choose `'off'` for the
limiter mode to compare with unlimited neutral diffusion.

To see where the cap matters, set
`neutral_flux_limiter_save_diagnostics = .true.` in `SWITCH_LST` and
inspect the [saved limiter fields](../docs/simulation/configuration.md#optional-neutral-limiter-and-balance-reporting).

## Limit parallel heat flux

Set `flux_limiter = .true.` in `SWITCH_LST`. On open field lines,
`c_fli = 0.6` and `c_fle = 0.3` in `PHYS_LST` set the ion and electron
fractions of the free-streaming flux. Smaller fractions give stronger
saturation. Compare upstream and target temperatures and parallel power flow.

### Legacy setup with a 50 eV conductivity ceiling

To reproduce the older heat transport prescription, disable free-streaming
limiting for both species and set both conductivity ceilings to 50 eV.
Edit the corresponding entries in the existing groups.

```fortran
&SWITCH_LST
    flux_limiter = .false.
/
&PHYS_LST
    T_fluxlim_maxi = 50.0
    T_fluxlim_maxe = 50.0
/
```

The plasma temperatures can exceed 50 eV. The ceiling bounds the parallel
conductivity at its classical 50 eV value. Neutral flux limiting is independent.
On closed field lines the diverted example also applies a mean-free-path
correction. For historical runs with classical core conduction, set
`core_heat_conduction_mode = 'off'` in `PHYS_LST`. See
[parallel heat conduction](../docs/models/heat-flux-limiter.md).

## Change cross-field transport

For uniform backgrounds, edit `diff_n`, `diff_u`, `diff_e` and `diff_ee`
in `PHYS_LST` in m²/s. To calculate core profiles, set
`transport_1d = .true.` in `SWITCH_LST` and copy the
[first transport model](diverted/transport_model_1.nml) to `transport_model.nml`.
Start with the
[steady continuation](diverted/README.md#4-explore-reduced-transport)
to see the effects of lower floors, inward pinch and profile relaxation.

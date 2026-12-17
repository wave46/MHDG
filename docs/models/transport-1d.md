# Reduced 1D transport

For the NGammaTiTe family, `transport_1d` supplies perpendicular diffusion
for particles, parallel momentum, ion energy and electron energy. Choose
`transport_model = 'bohm_gyrobohm'` (default) to calculate profiles from
the flux-surface averaged plasma state, with optional pinch. Choose
`'prescribed'` to supply diffusion profiles from a file.

In 3D both modes require an unperturbed axisymmetric equilibrium with
normalized poloidal flux and `npartor = 1`. All toroidal planes share
the same profiles. For calculated transport the solver averages the
conservative state and its poloidal gradients over the modeled toroidal
span before integrating each radial shell. The saved shell volumes
correspond to the modeled sector.

## Configuration

In the existing namelist blocks of `param.txt`, enable the model and select
its settings file:

```fortran
&SWITCH_LST
  transport_1d = .true.
/
&INPUT_LST
  transport_model_path = 'transport_model.nml'
/
```

Copy [test/transport_model.nml](../../test/transport_model.nml) to your run
directory as a starting point. Its `TRANSPORT_MODEL_1D_LST` namelist controls
diffusion, pinch and the regions where they apply, as described below. Set
`transport_model_path` to the file you intend to use; relative paths are
resolved from the solver's working directory. The default filename is
`transport_model.nml`.

### Prescribed diffusion

To supply an HDF5 table, use these settings in `transport_model.nml`.

```fortran
&TRANSPORT_MODEL_1D_LST
  transport_model = 'prescribed'
  profile_path = 'transport_profiles.h5'
  profile_operation = 'replace'  ! or 'add'
  transport_region_policy = 'core_only'
/
```

The solver reads the table at startup, including on restart. Relative paths
start in the working directory. Supply five finite, nonnegative vectors of
equal length at the file root. Use at least two strictly increasing
`rho_pol` samples (dimensionless, with `rho_pol = 1` at the LCFS). Give `d`, `mu`, `chii`
and `chie` in m²/s for the four equations in the order above. If present,
the scalar `size` must match the vector length.

Within selected regions, `replace` (default) sets the perpendicular
coefficients to the table values. `add` adds them to the background.
Interpolation is linear in `rho_pol` and holds the nearest endpoint
outside the table. The calculated model's floors, radial cutoff, relaxation
and pinch are inactive. The optional diffusion band and far-SOL minimum
still apply afterwards.

To migrate a legacy `import_diffusion_1D` run, enable `transport_1d`,
move `diffusion_1D_path` to `profile_path`, remove the old switch and use
`'add'` with `'legacy_all_regions'`. In decks that combine the old switch
with calculated transport, the solver adds the table before applying the
calculated model. The old switch cannot be combined with `'prescribed'`.
Older 3D solvers ignored the legacy import during assembly. It now applies
in supported 3D runs.

### Calculated diffusion

Ion and electron heat diffusion combine Bohm and gyro-Bohm contributions,
as described in the [NTCC/JETTO mixed-model reference](https://w3.pppl.gov/ntcc/JETTO/mixed_Bohm_gyro_Bohm/node4.html).
Particle and momentum diffusion are then derived from them. The
[diffusion expressions](#diffusion-model) below define these terms and the
electron-temperature drop used in the Bohm contribution.

| Settings | Purpose |
| --- | --- |
| `c_bohm_i`, `c_gyrobohm_i`, `c_bohm_e`, `c_gyrobohm_e` | Ion/electron Bohm and gyro-Bohm weights |
| `rho_core`, `rho_edge` | Reference radii defining the relative electron-temperature drop, $\Delta T_e$ |
| `c_bohm_n`, `c_bohm_n_rho_slope` | Particle-diffusion strength and radial taper |
| `prandtl` | Ratio of momentum diffusivity to modeled ion heat diffusivity |
| `diff_n_min_phys`, `diff_u_min_phys`, `diff_e_min_phys`, `diff_ee_min_phys` | Particle, momentum, ion-energy and electron-energy diffusion floors in m²/s |

The [normalization convention](#coordinates-and-normalization) below matters
when choosing the heat-diffusion weights from literature values.

### Prescribed transport band

An optional band prescribes a flat central diffusion level and smooth shoulders
that recover the existing local background. It can reduce or increase diffusion
near a selected flux surface. The band and far-SOL minimum are intended for
warm starts from an established plasma solution. Enable the band with plasma equation IDs in
`band_equations`; omission or `0` disables it. IDs, zero slots and duplicates
follow the same convention as `pinch_equations` below. Neutrals are excluded.

```fortran
  diffusion_coordinate = 'rho_pol_norm'
  band_equations = 1,2,3,4
  band_diff_phys = 0.05,0.05,0.10,0.10  ! [m^2/s]: particles, momentum, ions, electrons
  band_center = 1.0
  band_width = 0.02
  ! band_transition_width = 0.005      ! default: band_width/4 on each side
```

`diffusion_coordinate` defaults to `rho_pol_norm`. `band_width` is the **full
flat-plateau width**. Each shoulder has width `band_transition_width`; omit it or set `-1`
for the automatic quarter-width. With the example above, the plateau spans
0.99–1.01 and the shoulders recover the background at 0.985 and 1.015.
The full affected interval must lie at nonnegative rho, with positive widths
and distinct boundaries. Active diffusion targets must be finite and
nonnegative. Heat targets use the solver's [heat-diffusion convention](#coordinates-and-normalization).

To specify the band in metres at the outer midplane, use:

```fortran
  diffusion_coordinate = 'omp_distance'
  band_center = 0.0       ! R - R_sep [m], positive outward, at Z = Z_axis
  band_width = 0.004      ! 4 mm flat plateau; default 1 mm shoulder on each side
```

The solver locates the outboard separatrix and evaluates equilibrium flux at
the center and all four boundaries. Each position maps separately to
`rho_pol_norm`; the intervening smooth shoulders are evaluated in rho. Equal
OMP shoulder widths can therefore become unequal rho widths. All positions
must lie on the increasing normalized-flux outboard branch within the equilibrium
grid. The mapping is refreshed when the settings or equilibrium change and
rebuilt after model reinitialization. Rank zero prints the input metre positions
and corresponding rho values whenever the mapping is prepared. Runtime application
uses the prepared values without modifying geometry or shared state.

The band blends the perpendicular coefficient as
`C = (1-W)*C_background + W*C_band`, where `W` is one throughout the plateau,
zero outside the shoulders, and a cubic smoothstep across each shoulder.
Unselected channels keep their background. The isotropic contribution is
preserved. The analytic window supports bands narrower than the reduced grid.

The background includes the existing parameter-file diffusion, imported
addition and modeled replacement/blending. The band is applied afterward in
core, main SOL **and private flux**, independently of the background model's
region policy and outer cutoff. It requires the magnetic geometry cache and
does not act in undefined regions. The prescribed target may be below
`diff_*_min_phys`; those floors apply to the modeled background. Pinch and
raw-profile relaxation keep their existing definitions.

### Far-SOL diffusion minimum

An optional smooth ramp raises diffusion in main SOL and private flux after
applying the band. It never lowers an existing coefficient, never acts in the
core or undefined regions, and is independent of the background model's cutoff
and topology policy. It requires the magnetic geometry cache. Both features
belong to enabled `transport_1d`; neutrals and pinch remain unchanged.

```fortran
  far_sol_min_phys = 1.0,0.0,2.0,2.0  ! [m^2/s]: particles, momentum, ions, electrons
  far_sol_start = 1.15
  far_sol_width = 0.05
  ! far_sol_pfr_scale = 0.3333333333333333 ! default: 1/3
```

`far_sol_min_phys` defaults to four zeros (inactive); zero disables that channel.
The targets must be finite and nonnegative and use the same heat-diffusion
convention as the band. The main-SOL ramp starts at `far_sol_start` (default
1.15), reaches the full minimum at `far_sol_start + far_sol_width` (default
width 0.05), and uses cubic smoothstep between them. The local coefficient is
`C_final = C_band + V*max(C_far_min-C_band,0)`.

Both endpoints use the shared `diffusion_coordinate`. For example, with
`'omp_distance'`, `far_sol_start=0.04, far_sol_width=0.02` means onset 4 cm
outside the OMP separatrix and full minimum at 6 cm. Both positions map
individually to rho before constructing the ramp. Rank zero prints the OMP
positions and resolved rho, plus the PFR thresholds; rho inputs print just
the main-SOL/PFR thresholds. Mapping and refresh follow the band lifecycle.

The PFR ramp mirrors departure from rho=1, scaled by `far_sol_pfr_scale`
(default 1/3). For main-SOL endpoints `rho_start,rho_end`, its endpoints are
`1-scale*(rho_start-1)` and `1-scale*(rho_end-1)`. Thus 1.15–1.20 maps to
0.95–0.933333 in PFR: the minimum becomes fully active toward **smaller** rho.
Scaling applies after any OMP mapping, to both onset departure and ramp width.
The scale must be finite and positive; main-SOL endpoints must be distinct and
above one, and mirrored PFR endpoints must be distinct and nonnegative.

### Transport 1D relaxation

`transport_1d_relaxation` is the fraction of each new raw diffusion/pinch
profile used per update, with finite $0<\alpha\le1$ and default $\alpha=1$:

```math
C_k=(1-\alpha)C_{k-1}+\alpha C_{\mathrm{model}}(U_k,Q_k).
```

The first update uses the full proposal. Smaller values damp coefficient
feedback while preserving its converged fixed point. The setting is saved
at `/transport_1d/params/transport_1d_relaxation`.

### Pinch model and equation selection

Pinch adds radial convection to the selected plasma equations. Choose its
radial dependence with `pinch_model`; the [pinch expressions](#pinch-models)
below give the forms used in MHDG.

| `pinch_model` | Model | Strength controls | Reference or expression |
| --- | --- | --- | --- |
| `1` | Collisionality-dependent pinch; built-in default | `c_pinch`, `nu_th` | [Militello Asp et al. (2022), §2][militello] |
| `2` | Geometric / Polevoi-style baseline | `c_pinch` | [Polevoi et al. (2019), related geometric form][polevoi] |
| `3` | Constant speed inside the pinch window | `vpinch_const_phys` in m/s | [Prescribed constant velocity](#pinch-models) |

The supplied sample selects model `2` explicitly. If `pinch_model` is omitted
from the namelist, the solver uses model `1`.

Positive pinch is outward; negative pinch is inward. For models 1 and 2,
choose the sign through `c_pinch`; for model 3, use the sign of
`vpinch_const_phys`.

`pinch_equations` accepts up to four entries:

| ID | Conserved equation |
| --- | --- |
| `1` | Particles |
| `2` | Parallel momentum |
| `3` | Total ion energy |
| `4` | Electron energy |

Omission selects particles only. Examples are `pinch_equations = 1,2,3,4`
for all plasma rows, `3` for ion energy only, and `0` to disable pinch. Zero
entries are unused slots; repeated IDs select an equation once. IDs outside
0–4 and overlong lists are rejected. Each selected equation receives the
same velocity, sign, topology policy and radial window. Neutral rows remain
zero.

### Regions and radial windows

The radial coordinate is the normalized poloidal radius `rho_pol_norm`: zero
at the magnetic axis and one at the last closed flux surface (LCFS). It is
independent of the topology selection, so equal-radius points can belong to
different, disconnected regions.

| `transport_region_policy` | Included regions |
| --- | --- |
| `'legacy_all_regions'` | All regions (previous default) |
| `'core_and_main_sol'` | Axis-connected core and main scrape-off layer (SOL) |
| `'core_only'` | Axis-connected core (default) |

Before the optional diffusion band and far-SOL minimum, excluded regions
retain their background diffusion and receive zero 1D pinch.
The two topology-restricted policies require the magnetic geometry cache.
The main-SOL profile may extend beyond `rho_pol_norm = 1`; it is not clipped
at the LCFS. To apply modeled transport there, the corresponding radial cutoff
must also extend beyond one.

Modeled diffusion has full weight below
`rho_diffusion_model_max - rho_blend_width`, then blends smoothly into the
parameter-file coefficients. At and above `rho_diffusion_model_max`, the
parameter-file coefficients are retained. The configured diffusion floors
apply to the modeled coefficients before blending.

Pinch has its own window: it vanishes on axis, rises to full strength over
`rho_pinch_axis_width`, and falls to zero over `rho_pinch_edge_width` before
`rho_pinch_model_max`. It is zero at and beyond that outer cutoff. Both windows
use cubic smoothstep ramps.

## Model expressions

The expressions use flux-surface profiles. Here $p_e$ and $T_e$ are electron
pressure and temperature, $q$ is the safety factor, $\rho_s$ is the sound
gyroradius, $c_s$ is the electron-temperature sound speed, and $a$ is the
minor radius. The normalized poloidal radius is $\rho_{\mathrm{pol,n}}$.
Small denominator bounds are denoted by $\varepsilon$. The
[variable table](#coordinates-and-normalization) maps this notation to input
and code names.

### Diffusion model

The mixed Bohm / gyro-Bohm model is:

```math
\chi_i = c_{\mathrm{B},i}\,\chi_{\mathrm{B}} + c_{\mathrm{gB},i}\,\chi_{\mathrm{gB}},
\qquad
\chi_e = c_{\mathrm{B},e}\,\chi_{\mathrm{B}} + c_{\mathrm{gB},e}\,\chi_{\mathrm{gB}}.
```

with

```math
\chi_{\mathrm{B}}
= \rho_s c_s q^2 a\,
\frac{\left|\partial_r p_e\right|}{\max(p_e,\varepsilon)}\,
\Delta T_e,
```

```math
\chi_{\mathrm{gB}}
= \rho_s^2 c_s\,
\frac{\left|\partial_r T_e\right|}{\max(T_e,\varepsilon)},
```

and

```math
\Delta T_e
= \frac{T_e(\rho_{\mathrm{core}})-T_e(\rho_{\mathrm{edge}})}
        {\max\!\left(T_e(\rho_{\mathrm{edge}}),\varepsilon\right)}.
```

The particle and momentum transport are then built as

```math
d_{\mathrm{fs}}
= c_{\mathrm{B},n}\,
\max\!\left(1-c_{\mathrm{B},n,\rho}\rho_{\mathrm{pol,n}},0\right)\,
\frac{\chi_i\chi_e}{\max(\chi_i+\chi_e,\varepsilon)},
\qquad
\nu_{\mathrm{mom}} = \mathrm{Pr}\,\chi_i.
```

The particle-diffusion taper decreases linearly with normalized poloidal
radius and is bounded below by zero. Its default slope is
`c_bohm_n_rho_slope = 0.7`; setting the slope to zero removes the taper.
The same expression applies to selected main-SOL profiles beyond the LCFS.

### Pinch models

The model forms below use MHDG's normalized poloidal radius and outward-positive
velocity convention. The references in the selection table describe related
particle-pinch models; they do not define MHDG's equation selection or sign.

1. Militello-style collisionality suppression

```math
V_{\mathrm{pinch}}
= \min\!\left(1,\exp\!\left[1-\frac{\nu_{\ast}}{\max(\nu_{\mathrm{th}},\varepsilon)}\right]\right)
\; c_{\mathrm{pinch}}\, d_{\mathrm{fs}}\,
\frac{\rho_{\mathrm{pol,n}}}{\max(a_{\mathrm{minor}},\varepsilon)}
```

2. Geometric / Polevoi-style baseline

```math
V_{\mathrm{pinch}}
= c_{\mathrm{pinch}}\, d_{\mathrm{fs}}\,
\frac{\rho_{\mathrm{pol,n}}}{\max(a_{\mathrm{minor}},\varepsilon)}
```

3. Constant pinch

```math
V_{\mathrm{pinch}} = V_{\mathrm{const}}.
```

## Coordinates and normalization

The pinch expressions use the radial factor $\rho_{\mathrm{pol,n}}/a$.
The inverse aspect ratio entering the electron collisionality is

```math
\epsilon_{\mathrm{asp}}
= \frac{a\,\rho_{\mathrm{pol,n}}}{R_{\mathrm{maj}}}.
```

The correspondence between code names and physical notation is:

| Input or code name | Symbol | Meaning |
| --- | --- | --- |
| `rho_pol_norm`, `rho_grid` | $\rho_{\mathrm{pol,n}}$ | Normalized poloidal radius; `rho_grid` stores its profile samples |
| `rho_core`, `rho_edge` | $\rho_{\mathrm{core}}$, $\rho_{\mathrm{edge}}$ | Reference radii for the relative electron-temperature drop |
| `a_minor` | $a$, $a_{\mathrm{minor}}$ | Minor radius |
| `Rmaj` | $R_{\mathrm{maj}}$ | Major radius |
| `q_fs` | $q$ | Safety-factor profile |
| `eps_fs` | $\epsilon_{\mathrm{asp}}$ | Inverse-aspect-ratio profile |
| `nuestar_fs`, `nu_th` | $\nu_{\ast}$, $\nu_{\mathrm{th}}$ | Normalized electron collisionality and its suppression threshold |
| `c_bohm_n_rho_slope` | $c_{\mathrm{B},n,\rho}$ | Particle-diffusion taper slope |
| `prandtl` | $\mathrm{Pr}$ | Momentum-to-ion-heat diffusivity ratio |
| `c_pinch` | $c_{\mathrm{pinch}}$ | Signed pinch coefficient |
| `vpinch_const_phys` | $V_{\mathrm{const}}$ | Prescribed physical pinch speed in m/s |
| `refval_length`, `refval_time` | $L_0$, $t_0$ | Reference length and time for solver normalization |

With magnetic equilibrium geometry available, transport uses the radial
coordinate, topology region and increasing normalized-flux normal evaluated
at each volume or face quadrature point. The pinch direction follows that
normal independently of magnetic-field sign.

In MHDG's formulation, the stored ion and electron heat-diffusion coefficients
$\chi_i$ and $\chi_e$ correspond to **2/3 of the usual heat-conductivity
convention** used in transport literature. Account for this factor when
choosing the Bohm / gyro-Bohm weights.

The four `diff_*_min_phys` inputs are in m²/s, and `vpinch_const_phys` is in
m/s. They are converted to solver units when applying the model configuration,
using factors $t_0/L_0^2$ for diffusion and $t_0/L_0$ for velocity. Radial
coordinates and widths are dimensionless except for band/far-SOL inputs in
`omp_distance` mode, which are in metres. Model weights are dimensionless.

The mixed ion and electron diffusion profiles have a numerical lower bound
of `1.e-10` in solver units before particle and momentum diffusion are formed.
The physical diffusion floors specified in the namelist are applied later,
when coefficients are interpolated and blended into the solver equations. Pinch
models 1 and 2 use the modeled `d_fs` before those assembly floors.

## Output and interpretation

When transport is enabled and its profiles have been initialized, solution
HDF5 files contain the top-level group `/transport_1d`:

| Group | Contents |
| --- | --- |
| `/transport_1d/profiles` | `rho_grid`, `shell_weight`, conservative profiles `U_fs`, and radial-gradient profiles `Q_rad_fs` |
| `/transport_1d/coefficients` | `chi_i_fs`, `chi_e_fs`, `d_fs`, `nu_mom_fs`, `vpinch_fs` |
| `/transport_1d/params` | Model settings, including dimensionless `transport_1d_relaxation`, normalized floors/speed, region policy and equation selection |
| `/transport_1d/diagnostics` | Relative L2 differences between proposed and used coefficients, ordered by `coefficient_order` |

For `params/transport_model = 'prescribed'`, `params/profile_operation`
records how the table was applied and `profiles` contains only the supplied
radial grid. The pinch and relaxation defects are zero.

Plot the coefficients against the saved radial coordinate
`/transport_1d/profiles/rho_grid`, which can extend beyond the LCFS.

Saved coefficients are in solver units. Multiply
diffusion coefficients by $L_0^2/t_0$ to obtain m²/s, and `vpinch_fs` by $L_0/t_0$
to obtain m/s. These profiles precede the local topology masks, diffusion
floors, radial windows and blending used in assembly; they are not a map of
the effective coefficients at every mesh point.

When the band is enabled, `/transport_1d/params` additionally records
`band_equations` (sorted and zero-padded), `band_diff` (four targets in solver
units), `band_coordinate` (`rho_pol_norm` or `omp_distance`), `band_center`, `band_width`, the
effective `band_transition_width`, and `band_rho`. The five `band_rho` entries
are the inner shoulder boundary, inner plateau boundary, center, outer plateau
boundary and outer shoulder boundary. Center and widths retain the input
coordinate units (rho or metres); `band_rho` always contains normalized poloidal
radii. Saved raw profiles precede this band and the far-region ramp.

When a far-region minimum is active, the same parameter group records
`far_sol_min` (four normalized targets), `far_sol_coordinate`, `far_sol_start`,
`far_sol_width` (input-coordinate units), `far_sol_pfr_scale`, `far_sol_rho`
(main-SOL onset/full endpoints), and `far_sol_pfr_rho` (PFR onset/full endpoints).
Inactive features add no corresponding parameter datasets.

The effective pinch selection is saved as a sorted, zero-padded integer array
at `/transport_1d/params/pinch_equations`.

## References

- Mixed Bohm / gyro-Bohm online description from the NTCC/JETTO documentation:
  https://w3.pppl.gov/ntcc/JETTO/mixed_Bohm_gyro_Bohm/

- Final mixed model summary and coefficients:
  https://w3.pppl.gov/ntcc/JETTO/mixed_Bohm_gyro_Bohm/node4.html

- Validation paper for the mixed Bohm / gyro-Bohm model:
  https://scipub.euro-fusion.org/archives/jet-archive/validation-of-a-new-mixed-bohmgyro-bohm-transport-model-on-discharges-of-the-iter-data-base

- [E. Militello Asp et al., *JINTRAC integrated simulations of ITER scenarios
  including fuelling and divertor power flux control for H, He and DT plasmas*,
  Nuclear Fusion 62 (2022) 126033][militello], §2: collisionality-dependent
  particle pinch.

- [A. R. Polevoi et al., *Impact of Suprathermal Ions on Neutron Yield at
  Pre-DT Phase of ITER Operation* (2019)][polevoi], “1.5D transport simulations”:
  an example of a geometric particle-pinch form.

[militello]: https://scientific-publications.ukaea.uk/wp-content/uploads/MILITELLO_ASP_2022_NUCL-_FUSION_62_126033.PDF
[polevoi]: https://conferences.iaea.org/event/185/contributions/14942/attachments/8096/10672/ID7-POLEVOI.pdf

## Implementation notes

### Update and state

The model is refreshed once per Newton–Raphson iteration before Jacobian
assembly. The sequence in
[Main_utils.f90](../../src/Utils/Main_utils.f90) is:

1. `fs_transport%build_profiles(region_policy)` reduces the current solution.
2. `transport_model_1d%update_from_flux_surfaces(fs_transport)` copies the
   radial grid, builds temporary thermodynamic/geometry profiles, projected
   gradients, electron-temperature drop and collisionality, then computes
   diffusion and pinch, then applies optional coefficient-profile relaxation.
3. HDG assembly uses `apply_1D_diffusion(...)` and
   `compute_1D_pinch_matrix(...)`.

The transport object retains configuration, `rho_grid` and the five output
coefficient profiles and mixing history. Thermodynamic profiles, geometry, gradients,
collisionality, `a_minor`, `delta_te` and intermediate Bohm / gyro-Bohm values
belong to a temporary `transport_model_derived_t` used during one update.

Geometry-cache values are evaluated at quadrature points; the model does not
interpolate nodal radius or take the square root of interpolated nodal flux
when that cache exists. The compatibility path without a cache uses nodal
flux. If the supplied normal vanishes, `legacy_all_regions` alone permits
the legacy magnetic-field direction fallback; the restricted policies suppress
pinch at such points.

### Input defaults and checks

The input reader starts from the declared transport defaults, then applies
the entries in `TRANSPORT_MODEL_1D_LST`. Values not listed in that namelist
keep their defaults; the supplied sample makes its choices explicit and
differs from the defaults in several settings.

| Input condition | Reader behavior |
| --- | --- |
| A setting is omitted | Keep that setting's default |
| `transport_model_path` is empty | Use defaults without reading a file |
| The selected file cannot be opened | Print a warning and use defaults |
| The namelist cannot be parsed | Stop the run with an input error |

### Source map

All files below are in
[src/Models/NGammaTiTe/transport_1d/](../../src/Models/NGammaTiTe/transport_1d/):

| File | Responsibility |
| --- | --- |
| `flux_surface_transport_data.f90` | Reduce the current solution to flux-surface profiles |
| `transport_models_1d.f90` | Parent module, public interfaces and lifecycle |
| `transport_models_1d_config.f90` | Configuration, normalization, topology policy and pinch direction |
| `transport_models_1d_derived.f90` | Temporary data for one update |
| `transport_models_1d_update.f90` | Orchestrate the profile/model update |
| `transport_models_1d_diffusion_bohm_gyrobohm.f90` | Bohm / gyro-Bohm diffusion, collisionality and projected gradients |
| `transport_models_1d_pinch.f90` | Pinch models and their radial window |
| `transport_models_1d_runtime.f90` | Interpolation, diffusion mixing and pinch matrix |
| `transport_models_1d_common.f90` | Profile interpolation and analytic window helpers |
| `transport_models_1d_io.f90` | Save coefficients and settings to HDF5 |

### Extending the model

For a new diffusion model, keep the reduced-profile build unchanged, implement
the model in a dedicated submodule, and write its outputs into the persistent
coefficient arrays on `transport_model_1d_t`.

For a new pinch model, implement it in `transport_models_1d_pinch.f90` and
select it in `tm1d_compute_pinch_profile`. Keep its runtime application in
`transport_models_1d_runtime.f90` unchanged.

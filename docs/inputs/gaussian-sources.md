# Gaussian volume sources

Use these sources to prescribe plasma or neutral injection, signed parallel
forces and ion or electron heating. All strengths are nominal full-torus totals.

## Specifying a source

Append one `GAUSSIAN_SOURCE_LST` group to `param.txt` per shape. Here the
ions and electrons share a heating profile while the neutral injection
has a different centre and width.

```fortran
&GAUSSIAN_SOURCE_LST
  dr = 0.1, dz = 0.0, sigmar = 0.25, sigmaz = 0.30
  ion_power = 10000, electron_power = 5000
/
&GAUSSIAN_SOURCE_LST
  dr = 0.3, dz = -0.1, sigmar = 0.10, sigmaz = 0.15
  neutral_particle_rate = 1e19
/
```

| Nominal full-torus input | Unit | Applied to |
| --- | --- | --- |
| `particle_rate`, `neutral_particle_rate` | particles/s | Plasma and neutral density |
| `parallel_force`, `neutral_parallel_force` | N | Plasma and neutral parallel momentum, signed along the positive parallel direction |
| `ion_power`, `electron_power` | W | Ion and electron energy |

Omitted strengths are zero. Rates and powers must be nonnegative. Injection
adds only particles unless you specify a force or power too. Each nonzero
channel requires its equation. Plasma injection requires conservative
density (`logrho = .false.` in isothermal models).

## Position and deposited totals

Choose one way to locate each profile in metres.

- Set `dr` and `dz` to follow the current magnetic axis. Both offsets
  default to zero. Nodal equilibria use the minimum-flux node. Circular
  cases use the centre `(R0, 0)` from `GEOM_LST`.
- Set both `r_center` and `z_center` for a fixed position, even when the
  equilibrium moves. Omit `dr` and `dz` in this group. Standalone 3D field
  grids require fixed positions because they supply no magnetic axis.

For example, `r_center = 2.3, z_center = -0.1` places the centre at
$R=2.3$ m and $Z=-0.1$ m. The radius must be positive.
Both widths are positive 1/e distances in metres.
For a nominal total $Q$, centre $(R_c,Z_c)$ and widths $\sigma_R,\sigma_Z$,
the local source per cubic metre is

$$
S(R,Z) = \frac{Q}{2\pi^2 R_c\sigma_R\sigma_Z}
\exp\left[-\left(\frac{R-R_c}{\sigma_R}\right)^2
          -\left(\frac{Z-Z_c}{\sigma_Z}\right)^2\right].
$$

The prefactor uses the analytical poloidal integral
$\pi\sigma_R\sigma_Z$ and the circumference $2\pi R_c$. The source is
uniform in toroidal angle. A 40° sector receives one ninth of the amount
deposited on the corresponding full-torus mesh.

The solver sets the profile to zero beyond three widths in either
direction. This cutoff alone removes about 0.0044% of the nominal total.
Any part outside the mesh is also lost. **The solver does not increase
the peak to compensate for clipping.** A profile entirely outside the
mesh contributes zero. Check the integrated prescribed source in the
balance diagnostics, especially for narrow profiles or centres near a wall.

## Migrating existing sources

Cases 51, 52, 53 and 55 in 3D and cases 52, 61 and 62 in 2D no longer
supply their former volume sources automatically. When a retired source
would have applied, the solver warns once at startup and continues.
Old case 52 coefficients are accepted but ignored. Specify the desired
sources explicitly. A width in normalized flux from case 52 cannot be
used directly as a width in metres. Check the deposition profile and
integrated rates.

All groups contribute independently alongside `heating_power` and
[imported heating](heating.md). To replace a legacy Gaussian, copy
`heating_dr`, `heating_dz`, `heating_sigmar` and `heating_sigmaz` to
`dr`, `dz`, `sigmar` and `sigmaz`. Split the full power $P$ into
`ion_power` = $fP$ and `electron_power` = $(1-f)P$, then set the old
`heating_power` to zero. Use `heating_ion_fraction` for $f$. If omitted,
`heating_equation = 3` puts all power into ions and `4` into electrons.

Both input forms use the same analytical normalization. The legacy
`heating_power` option retains its cutoff for normalized peak amplitudes
at or below $10^{-10}$. Explicit source groups have no such threshold.

## Restart and output

Restarts read the current `param.txt`. The solution records active groups
in input order and physical units under
`/simulation_parameters/physics/gaussian_sources`. When any centre is
fixed, `r_center_m` and `z_center_m` store its coordinates. Entries with
zero `r_center_m` use the offsets. Legacy heating stays in the original
`physics/heating_*` datasets.

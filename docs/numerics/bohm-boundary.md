# Smooth Bohm momentum boundary condition

For the 2D temperature models, the Bohm, pump and puff boundaries impose
an outward parallel velocity on slow flow and allow sufficiently fast
outflow to pass freely. Two choices determine the momentum condition.

1. **Target speed.** The imposed speed is $A\beta c_s$. Grazing incidence
   reduces $A$. Low ion total energy density reduces $\beta$.
2. **Release to free flow.** The free-flow weight $p_F$ rises smoothly from
   zero to one as the outward trace Mach number increases from $1/\beta$
   to $1/\beta+0.20$. Lower energy delays release. Changing the angle
   alone leaves these Mach thresholds fixed.

The conventional **Bohm–Chodura criterion** calls for sonic or supersonic
outward parallel flow ($M\ge 1$). At a divertor plate or other wall
surface above the grazing-angle threshold ($A=1$) and well above the ion
energy density threshold ($\beta\simeq1$), expect $M$ close to one on the
imposed branch. The default condition sets a target of $M=A\beta$ and
enforces it weakly, so $M$ can fall slightly below one. At grazing
incidence or low energy density the target can be substantially lower.

![Bohm target factors versus grazing angle and ion energy, free-flow weight versus Mach, and a three-weight example](figures/bohm-blend.png)

*The top panels show the target factors separately. The bottom panels vary
Mach at fixed energy factor. The curve for $\beta=1$ has energy suppression
disabled. The shaded band marks the transition to free flow.*

**Reading the lower-right panel.** Pick the current outward Mach number
$M$ at the wall and read the three curves vertically. Their heights are
weights in the momentum equation and always add up to one. The orange
curve shows the same free-flow weight as the dashed blue curve in the
lower-left panel, on a narrower Mach range.

Here a grazing angle of about $0.286°$ gives $A=0.5$ with the default
threshold. At four times the energy threshold, $\beta=0.8$. The imposed
speed is therefore $A\beta c_s=0.4c_s$. The solver represents this target
by giving 60% weight to zero momentum and 40% to outward sonic momentum.

| Wall Mach number | Zero $p_0$ (grey) | Sonic $p_s$ (teal) | Free $p_F$ (orange) |
| --- | ---: | ---: | ---: |
| $M\le 1.25$ | 60% | 40% | 0% |
| $M=1.35$ | 30% | 20% | 50% |
| $M\ge 1.45$ | 0% | 0% | 100% |

Across the shaded band, the adjacent element momentum gradually takes
over. At $M=1.35$ it carries half the weight. The imposed target keeps
the other half, so both the grey and teal weights halve together.
The solver uses $M$ to evaluate these weights and solves the
[boundary equation](#boundary-equation-and-cases) for the wall velocity.

This fluid boundary model regularizes the momentum condition. It does
not resolve the kinetic sheath. The energy sheath conditions and
[wall recycling](../models/wall-recycling.md) have separate flux laws.
[Isothermal models](#isothermal-models) use a different switch.

## Target and weights

The solver uses the face trace $\widehat U$ to evaluate the Mach number,
sound speed and energy factor. The free branch uses the adjacent element
momentum $U_2$. With unit magnetic direction $b$, outward wall normal
$\nu$ and sign $s_n=\mathrm{sign}(b\cdot\nu)$, define

```math
M=\frac{s_n\widehat U_2}{\widehat U_1c_s(\widehat U)},\qquad
E=\max(\widehat U_3,10^{-20}),\qquad
\beta=\frac{E}{E+E_{\rm th}}.
```

For positive thermal energies, $c_s^2=(T_i+T_e)/m_i$ with temperatures
in energy units. The sign makes $M$ positive for outward flow on either
target. Inward flow cannot activate the free branch.

Both thresholds are set in `PHYS_LST`.

- **`bohmth = 0.01`** is the default threshold on $|b\cdot\nu|$.
  For a grazing angle $\theta$ measured from the wall,
  $|b\cdot\nu|=\sin\theta$. The angular reduction ends at about $0.573°$.
- **`bohm_energy_thresh = 2e-4`** is the default $E_{\rm th}$ in solver
  units. It acts on the ion **total energy density**, including parallel
  kinetic energy. At $E=E_{\rm th}$ the target is halved and release
  starts at $M=2$.

With the current physical normalization, $n_{\rm ref}=10^{19}$ m⁻³,
$u_{\rm ref}\simeq1.384\times10^4$ m/s and
$E_{\rm ref}=m_i u_{\rm ref}^2/e\simeq4.00$ eV,

```math
\widehat U_3=\frac{n_i}{n_{\rm ref}}\left[
\frac{3T_i[\mathrm{eV}]}{2E_{\rm ref}[\mathrm{eV}]}
+\frac12\left(\frac{u_\parallel}{u_{\rm ref}}\right)^2\right].
```

At zero flow the default threshold corresponds to
$n_iT_i\simeq5.34\times10^{15}$ eV m⁻³, or $T_i\simeq0.053$ eV at
$n_i=10^{17}$ m⁻³. Parallel flow raises $E$ at fixed density and temperature.
In a simulation the Mach number and energy factor can therefore change
together. The plots isolate their separate effects.

Both inputs must be finite. Set $E_{\rm th}=0$ to disable energy suppression
($\beta=1$). Negative energy thresholds are invalid. The numerical floor
$10^{-20}$ has zero derivative at and below the clipping point.

For positive angular threshold, use the clipped cubic $S(z)=z^2(3-2z)$
on $(0,1)$, zero below and one above.

```math
A=S\!\left(\frac{|b\cdot\nu|}{\texttt{bohmth}}\right),\qquad
w=1-S\!\left(\frac{M-1/\beta}{0.20}\right),
```

```math
p_0=w(1-\beta A),\qquad p_s=w\beta A,\qquad p_F=1-w.
```

These nonnegative weights sum to one. The imposed part combines zero
momentum ($p_0$) and outward sonic momentum ($p_s$). The free part ($p_F$)
uses the element momentum. Both cubic transitions have zero slope at their
endpoints.

For `bohmth <= 0`, $A=1$ at nonzero incidence. At exact tangency $A=0$
and the Mach selector takes $s_n=+1$ for either sign of floating-point
zero. Geometry stays fixed during each Newton solve.

## Boundary equation and cases

For diagonal stabilization, the momentum equation is

```math
B_2=\tau_{22}\left[p_ss_nc_s\widehat U_1+p_FU_2-\widehat U_2\right]
-r_g g_2(\widehat U,Q)=0,\qquad
r_g=\begin{cases}1,&\texttt{bohm\_momentum\_always\_include\_diffusion=true},\\
p_F,&\texttt{false}.\end{cases}
```

Here $g_2$ is the normal diffusive momentum flux, $Q$ holds the element
gradients and $\tau_{22}$ is the momentum stabilization coefficient.

- **Default** (`bohm_momentum_always_include_diffusion = .false.`).
  The factor $r_g=p_F$ suppresses momentum diffusion on the imposed
  branch and restores it through the release band. In the example at
  $M=1.35$, half of $g_2$ enters the equation.
- **Full diffusion** (`.true.`). The factor $r_g=1$ retains the full
  flux even on the imposed branch. There the local relation becomes

```math
M=\beta A-\frac{s_ng_2}{\tau_{22}\widehat U_1c_s}.
```

The diffusive term can shift the trace Mach above or below the target.
Both settings retain full diffusion on the free branch. The flag also
applies to isothermal Bohm faces.

## Isothermal models

For NGamma and NGammaNeutral, the target speed uses the normalized plasma
trace density $\hat n$ and the suppression factor
$\beta_n=\max(\hat n,0)/(\max(\hat n,0)+n_{\mathrm{th}})$.
Set the dimensionless $n_{\mathrm{th}}$ with `bohm_density_thresh` in
`PHYS_LST`. It defaults to `0.01`, giving half the sound speed at
$10^{17}$ m⁻³ with the standard density scale. Set `0` for $\beta_n=1$.
Near tangency,
`bohmth` linearly tapers the magnitude of the signed target $\beta_n c_s$ to
zero. Outside that taper, the wall uses the element momentum when
$\beta_n |\hat u_\parallel|>c_s$. The isothermal factor stays fixed during
each Newton linearization. `bohm_energy_thresh` applies to temperature models.

## Linearization and ownership

`bohm_boundary` evaluates weights and their trace derivatives through separate
angle, suppression and Mach helpers. HDG assembly owns matrix insertion.
Let $c=p_ss_nc_s$ and $f=p_F$. With tau and transport held fixed, the added
momentum terms are

```math
\frac{\partial B_2}{\partial U_j}=\tau_{22}f\delta_{j2},\qquad
\frac{\partial B_2}{\partial Q}=-r_g\frac{\partial g_2}{\partial Q},
```

```math
\frac{\partial B_2}{\partial\widehat U_j}
=\tau_{22}\left[c\delta_{j1}+\widehat U_1\frac{\partial c}{\partial\widehat U_j}
+U_2\frac{\partial f}{\partial\widehat U_j}-\delta_{j2}\right]
-r_g\frac{\partial g_2}{\partial\widehat U_j}
-g_2\frac{\partial r_g}{\partial\widehat U_j}.
```

| Contribution | Destination |
|---|---|
| Free element momentum | `Alu` |
| Trace momentum, target density, sound speed and weight derivatives | `All` |
| Direct and $W_2$ gradient derivatives | `Alq` |
| $W_2$ trace derivatives | `All` |
| Optional diffusion-weight derivative $`-g_2\,\partial p_F/\partial\widehat U`$ | `All`; its contraction with $\widehat U$ also enters affine `fh` |
| $`\tau_{22}(\widehat U_1\,\partial c/\partial\widehat U+U_2\,\partial f/\partial\widehat U)\cdot\widehat U`$ | Affine `fh` |

The same $r_g$ scales direct and $W_2$ diffusion and all their state/gradient
derivatives. With $\delta=w=p_0+p_s$, the derivative term for $r_g=p_F$ is
$`+g_2\,\partial\delta/\partial\widehat U`$. It adds no element-state
column: the weights depend on the trace. Balance diagnostics use the same
multiplier for both diffusion contributions.

The absolute Newton RHS is $Jx-B$. Sound speed has degree zero, so
$(\partial c_s/\partial\widehat U)\cdot\widehat U=0$. Suppression has
$(\partial\beta/\partial\widehat U)\cdot\widehat U=\beta(1-\beta)$ above
the floor: its Jacobian and affine terms remain. The Mach threshold is also
differentiated.

The optional NeutralGamma target uses the same active weight $w$, including
its derivative and affine term; its velocity coefficient remains lagged.
Balance diagnostics use the assembled nonlinear target, without affine terms.

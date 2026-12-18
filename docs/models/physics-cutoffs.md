# Physics cutoff conventions

A cutoff limits the evaluation of a particular law. It leaves the
conserved plasma state unchanged, so a finite source or flux alone cannot
establish that a Newton iterate is physically admissible.

## General conventions

- Apply temperature limits to the local temperature, including its
  density dependence. The physical threshold is independent of normalization.
- A frozen coefficient has zero derivative in its frozen arguments,
  including at the threshold. Other state-dependent factors still
  contribute to the Jacobian.
- Check the treatment of zero and negative trial states separately.
  A numerical tolerance on a denominator has no physical meaning as
  a temperature or density floor.

## Adopted Ohmic convention

Set `OhmicSrc = .true.` and supply `Zeff` or a [charge history](../inputs/controls.md).
With $T_e$ in eV and $j_\phi$ in A/m², the heating rate in W/m³ is

$$
Q_\Omega=\eta_1 Z_{\mathrm{eff}}\,T_e^{-3/2} j_\phi^2,
\qquad
\eta_1=\frac{0.51\sqrt{m_e e}\ln\Lambda}{3(2\pi)^{3/2}\epsilon_0^2}
\simeq 7.8972\times10^{-4}\ \Omega\,\mathrm{m}.
$$

The solver uses $\ln\Lambda=15$ and computes the normalized coefficient
at startup and restart. With the diverted example's reference scales,
`/simulation_parameters/physics/ohmic_coeff` is about `4.786e-14`.
Legacy `Pohmic` inputs are ignored with a warning.

The source switches off at **0.1 eV** and recovers the original law at **1 eV**.
These are physical electron temperatures, converted once to thresholds on
`U4/U1` using the run's reference temperature and `Mref`.

| Local state | Ohmic heating | State Jacobian |
| --- | --- | --- |
| Density $\le 0$ | Zero | Zero |
| Positive density, $T_e\le0.1$ eV, including negative electron energy | Zero; resistivity is not evaluated | Zero |
| Positive density, $0.1<T_e<1$ eV | $w(T_e)\eta(T_e)j_\phi^2$ | Derivative of both the weight and resistivity |
| Positive density, $T_e\ge1$ eV | Original temperature-dependent law | Derivative of that law |

For $`x=(T_e-0.1\,\mathrm{eV})/(0.9\,\mathrm{eV})`$, the transition weight is
$w=3x^2-2x^3$. The shared `smooth_transition` utility clips this cubic to zero
below $x=0$ and one above $x=1$, with zero slope at both endpoints. The source
and its state Jacobian are continuous at both temperature thresholds.

Below the cutoff the solver skips the singular resistivity law. Inside
the transition the source can exceed the old 1 eV capped value. This
regularization does not bound total Ohmic power.

See also the [heat-flux limiter](heat-flux-limiter.md) and
[AMJUEL rates](amjuel-rates.md).

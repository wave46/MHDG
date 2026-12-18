# Absolute and incremental Newton formulations

In `NUMER_LST`, `newton_formulation='incremental'` (default) or `'absolute'`
selects the linear unknown in the main `MHDG` driver. Incremental solves use
the equations assembled by the selected model in 2D and in toroidal 3D.
The manufactured-solution `Convergence` driver requires `absolute`.

For the complete current state $X_k=(U_k,Q_k,\widehat U_k)$ and the assembled
tangent $J_k$, the equivalent systems are

```math
J_kX_{\mathrm{trial}}=J_kX_k-F(X_k),\qquad
J_k\Delta X=-F(X_k),\qquad X_{\mathrm{trial}}=X_k+\Delta X.
```

The assembled tangent includes the selected coefficient derivatives and lagged
coefficients. Incremental form asks the linear solver to resolve the correction
directly. Residual reconstruction and local elimination involve cancellation;
roundoff and linear-solver tolerances can affect the numerical trajectory.

## Local elimination

Write $R_U,R_Q,R_{\widehat U}$ for the three current
[HDG residual blocks](hdg-residuals.md). The gradient residual already includes
the inverse gradient mass. The incremental local equations are

```math
\begin{aligned}
A_{uu}\Delta U+A_{uq}\Delta Q+A_{ul}\Delta\widehat U&=-R_U,\\
\Delta Q+M_Q^{-1}(A_{qu}\Delta U+A_{ql}\Delta\widehat U)&=-R_Q.
\end{aligned}
```

`HDG_mapping` eliminates the element unknowns in favour of face unknowns.
Define $B=A_{uu}-A_{uq}M_Q^{-1}A_{qu}$ and
$C=A_{ul}-A_{uq}M_Q^{-1}A_{ql}$. Its incremental maps are

```math
\begin{aligned}
\Delta U&=-B^{-1}C\Delta\widehat U+U_0,
&U_0&=B^{-1}(-R_U+A_{uq}R_Q),\\
\Delta Q&=-M_Q^{-1}(A_{qu}\Delta U+A_{ql}\Delta\widehat U)-R_Q.
\end{aligned}
```

The constant part of the second map is $Q_0=-M_Q^{-1}A_{qu}U_0-R_Q$, stored
as `L0`. A restart or mesh transfer can leave a nonzero gradient residual;
$R_Q$ carries this mismatch into the correction.

`HDG_assembly` inserts these maps into the face equations and sums neighbouring
contributions into the global trace system. With the map slopes stored as
`UU` and `LL`, its element contributions are

```math
K^e=A_{lu}\,\mathrm{UU}+A_{lq}\,\mathrm{LL}+A_{ll},\qquad
b^e=-R_{\widehat U}-A_{lu}U_0-A_{lq}Q_0.
```

`element_conservation_residual`, `element_gradient_residual` and
`element_trace_residual` contain the current element
contributions $R_U^e,R_Q^e,R_{\widehat U}^e$, before neighbouring trace rows
are summed. Each array column holds one element's equation residual vector.
Diagnostic norms are calculated separately. Mapping takes
the first two to form its constant terms; assembly takes the third to form
the trace load. Calls without these optional arguments use the absolute
affine loads from the physical assembly arrays.

## Driver and boundary handling

Each [Newton iteration](../simulation/solver-flow.md) assembles at the current
state and evaluates any required residual. Incremental solves and optional
monitoring share this evaluation. After the selected stopping check, local
elimination and global assembly prepare the trace solve; local reconstruction
then recovers the element unknowns.

Unknown trace increments are solved globally. Prescribed traces have zero
increments; their boundary data are already eliminated into local loads.
An absolute solve reconstructs $X_{\mathrm{trial}}$; an incremental solve
reconstructs $\Delta X$. Damping gives, respectively,

```math
X_{k+1}=X_k+\lambda(X_{\mathrm{trial}}-X_k),\qquad
X_{k+1}=X_k+\lambda\Delta X.
```

A failed solve or nonfinite trial restores the saved current state.

The 2D periodic assembler retains separate unknowns on paired boundary faces.
Their current values can differ in an initial guess, after mesh transfer, or
during damped iteration. A copied row replaces one face column by its partner.
If its original condensed residual is $r_a$, replacing $\widehat U_a$ by
$\widehat U_b$ gives $r_b=r_a+K_{aa}^e(\widehat U_b-\widehat U_a)$.
Its incremental right-hand side is therefore
$-r_a-K_{aa}^e(\widehat U_b-\widehat U_a)$, using corresponding trace nodes.
The 3D toroidal seam has a shared trace unknown. The two incident prisms
contribute to the same increment row there, as on other toroidal caps.

The selected formulation is printed with numerical settings and saved as
`newton_formulation` in the HDF5 numerical-parameter group. It is independent of
`newton_convergence` and `residual_diagnostics_mode`.

## Backtracking for density and temperature positivity

2D temperature models enable positivity backtracking by default.
Set `newton_positivity_backtracking = .false.` in `NUMER_LST` to disable it.
Each Newton iteration
tries its scheduled damping first. At every volume quadrature point, the trial
must have finite plasma variables, positive plasma density, and positive ion
and electron thermal energies. With `check_neutral_positivity = .true.` in
`NUMER_LST`, raw neutral density must also be finite and nonnegative at
solution nodes and volume quadrature points of owned elements. The same
neutral criterion applies to convergence and recovery checkpoints. If any MPI
rank rejects the trial, all ranks halve the damping and retest the same
Newton direction on the same mesh. At the Newton iteration limit, legacy
`time_init` and `diffred` runs can still write the last finite iterate
for inspection or continuation, even when its neutral density is negative.

`newton_backtrack_min` sets the absolute damping floor and defaults to 0.01.
It must be in (0, 1]. The solver tries the floor once if halving would cross
it. A scheduled factor already below the floor gets one attempt at that factor.
On success, one factor applies to the volume state, gradients and face trace.
The next iteration starts directly at its own scheduled damping. If every
trial fails, the solver restores the previous iterate and invokes its existing
domain recovery.

# SolEdge-HDG simulation guides

For a first calculation, follow the [installation guide](installation.md)
and [plot a small 2D solution](../README.md#first-checkpoint-and-plot).
If you already have results, see [saved solutions](simulation/restart-and-output.md)
or the [IMAS and historical examples](simulation/demo-data.md).

## Preparing a discharge

See [Changing the physics](../examples/parameters.md) for examples of
sources, wall settings, flux limiters and reduced transport.

Begin with a [parameter template](simulation/configuration.md#choose-a-starting-configuration)
and a [mesh that follows the wall](simulation/configuration.md#prepare-geometry-and-physical-inputs).
The same wall tags determine where gas enters and where particles are pumped.

- [Magnetic equilibrium](inputs/equilibrium.md) covers the input grid,
  flux and current conventions, COCOS and time-dependent fields.
- [External heating](inputs/heating.md) describes how to supply ion and
  electron power densities and check the deposited power.
- The [Gaussian sources guide](inputs/gaussian-sources.md) explains how to normalize
  particle, momentum and energy injection.
- [Puff and density feedback](inputs/controls.md) explains how to prescribe
  a time history or control the density measured along a chord.

## From startup to a physical transient

1. [Establish a plasma and reduce diffusion](simulation/configuration.md#obtain-an-initial-plasma-and-reduce-diffusion).
   High initial diffusivities help the plasma relax. The
   [diverted example](../examples/diverted/README.md)
   illustrates this approach with a smooth wall and an aligned mesh.
2. [Select a steady restart](simulation/configuration.md#select-a-steady-restart).
   Check the transport coefficients and convergence before
   [scanning the puff rate](simulation/configuration.md#exploratory-steady-puff-scans).
3. [Advance a moving equilibrium](simulation/configuration.md#advance-a-moving-equilibrium).
   Choose [timesteps](simulation/time-stepping.md) that resolve the input
   histories. A [physical restart](simulation/restart-and-output.md#starting-from-a-saved-solution)
   continues the clock and any active feedback.

## Interpreting the plasma and wall fluxes

- [Wall recycling](models/wall-recycling.md) distinguishes ion recycling
  from neutral reflection and explains how both enter the particle balance.
- The [Bohm boundary condition](numerics/bohm-boundary.md) sets the
  parallel flow at the wall, pump and puff boundaries.
- [Reduced 1D transport](models/transport-1d.md) describes the radial
  profiles, pinch direction and regions where the model applies.
- [Parallel heat transport](models/heat-flux-limiter.md) covers free-streaming
  limits and corrections on closed field lines.
- [Ion–electron energy exchange](numerics/temperature-exchange.md) explains
  how collisions bring the two temperatures closer together.
- [AMJUEL rates](models/amjuel-rates.md) and [physics cutoffs](models/physics-cutoffs.md)
  describe the treatment of low densities, temperatures and extrapolated rates.
- [Balance diagnostics](simulation/configuration.md#optional-neutral-limiter-and-balance-reporting)
  explain which quantities are integrated over the full torus.

## Numerical methods and convergence

- [Mesh adaptation](numerics/adaptivity.md) covers alignment, resolution,
  transfer between meshes and the [BAMG insertion error](numerics/adaptivity.md#known-issue-with-bamg-point-insertion-error-1001).
- [HDG residuals](numerics/hdg-residuals.md) and the [Newton formulation](numerics/newton-formulation.md)
  explain how to judge nonlinear convergence.
- [Newton response analysis](numerics/newton_response_attribution.md)
  shows how individual equation terms contribute to a local update.
- [Diffusion in HDG](numerics/diffusion.md) describes the element and face
  fluxes and gradients. See [thermal stabilization](numerics/thermal-stabilization.md)
  for the `stab` settings.
- [Solver sequence](simulation/solver-flow.md) follows initialization,
  assembly, step acceptance and recovery.
- [MPI partitioning](simulation/configuration.md#mpi-mesh-partitioning) and
  [linear solvers](simulation/configuration.md#linear-solver-selection)
  cover parallel runs and factorization choices.

## Verification and development

The [regression guide](../regression_tests/README.md) describes reference
solutions and parallel comparisons. The [unit tests](../unit_tests/README.md)
check individual methods. Implementation notes cover
[one-dimensional splines](numerics/splines.md),
[exact real comparisons](development/real-comparisons.md) and
[debug build warnings](development/debug-warnings.md).

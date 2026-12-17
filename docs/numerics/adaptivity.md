# Mesh adaptivity

Mesh adaptivity is configured in `ADAPT_LST`. It controls spatial mesh
resolution independently of numerical timestep selection. Temperature
models enable adaptation by default with `evaluator = 3`, `shockcp_adapt = 2`
and `gradient_spacing_ratio = 0.15`. Gradient sizing, the oscillation
indicator and the reconstruction estimator default to plasma density,
both temperatures and neutral density when present (`1,7,8,11`).
Mode 3 uses only gradient sizing and the indicator.
Divergence and oscillation recovery allow 3 and 4 refinements per step.
Set `adaptivity = .false.` for a fixed mesh during the solve.

During remeshing, `mesh_size_min` and `mesh_size_max` in `ADAPT_LST`
bound target lengths in metres for all sizing modes. Their defaults
are $5\times10^{-7}$ m and $0.20$ m. The solver applies these values to the
background widths and sets both Gmsh global sizes after loading the geometry.
CAD constraints and meshing can affect the lengths of individual edges.

## Directional triangles

2D and toroidal 3D temperature models use directional BAMG triangles by
default. The stretch cap `alignment_max_stretch` defaults to 20.
Setting `align_mesh = .false.` uses
isotropic Delaunay triangles and ignores the stretch setting. An explicit cap
of one also selects Delaunay. CAD constraints, grading and order elevation
can change the aspect ratios of individual triangles.

At each remesh the transfer checkpoint supplies the HDG gradients. Select
physical fields with `gradient_fields`, using the same IDs as `param_est`.
For each selected field the solver integrates $\nabla f\,\nabla f^T$ over
the donor cell and divides by the integral of $f^2$. Parallel velocity uses
the integral of $c_s^2$ as its reference. The cell tensors add with unit
weight. Their average at each shared vertex gives the principal directions.
The larger eigenvalue sets the short axis. Normalizing by that eigenvalue
gives a shape $S$ with unit short-axis coefficient. The stretch cap bounds
the long axis, and a uniform field gives an isotropic shape.

In 3D, each toroidal solution plane contributes a tensor built from its
radial and vertical gradients. The angular average of those tensors gives
the directions and stretch of a single poloidal mesh, which is then
extruded at the existing toroidal resolution. For gradient-length sizing,
the smallest width requested at each vertex across the planes sets the
gradient constraint.

With estimator or indicator sizing, the incoming triangle length is
$h_K=\max_e\sqrt{e^T\bar S_K e}$ over its three corner edges.
Here $\bar S_K$ averages the corner shapes. The existing sizing rule then
sets the target width $h_\star$. BAMG receives $S/h_\star^2$ at each vertex.

Both meshers generate linear triangles first. For order two or higher,
the solver curves the triangles to the requested order and checks
Gmsh's minimum scaled Jacobian (`minSJ`) on each triangle. If every value is
finite and positive, it accepts the curved mesh directly. For a flagged
triangle, the solver translates the nodes to a local origin and rechecks the
curved map. It accepts the triangle if the Bernstein derivative
controls establish a positive Jacobian throughout its interior and edges.
The solver splits each boundary edge shared with a triangle that still fails.
It divides the edge chord length by the nearest donor edge length on the same
CAD curve, rounds up, and inserts two to four segments. Other wall edges keep
their spacing while the surface is regenerated. Each new remesh starts from
the current size field.
Set `max_boundary_repairs` in `ADAPT_LST` to choose the number of retries
after the initial candidate (default 20). With zero retries the solver still
checks the candidate and rejects it if folded. Each attempt checks `max_elements`.
Only an accepted candidate is written to disk.

### Known issue with BAMG point insertion (error 1001)

On very fine directional meshes, Gmsh 4.14.1 can report `PB insert point`,
followed by `Fatal error in the meshgenerator 1001` and `BAMG failed`. In one
reproduced case, single-precision rounding placed a proposed interior point
just outside a wall segment during linear triangle generation. Increasing
`max_boundary_repairs` cannot help at this stage. Those retries begin after
BAMG has produced a linear mesh.

MHDG already reduces sensitivity to coordinate roundoff by centering BAMG's
geometry and sizing field near the boundary points with the smallest requested
widths. It restores the physical coordinates before exporting the mesh. This
translation is available for Gmsh's built-in geometry kernel. If the geometry
cannot be translated as a whole, MHDG uses the original coordinates.

If the same insertion error persists, the following optional change for **Gmsh
4.14.1** evaluates the edge-crossing weights in double precision. It resolved
the reproduced insertion failure. Very fine meshes can still fail with error
1001 after applying it.

For an existing shared-library build, set the paths below to the original
source and configured build directories. Check the install prefix before
installing over the library used by MHDG.

```bash
gmsh_src="$HOME/libs/gmsh-4.14.1-source"
gmsh_build="$gmsh_src/build"
grep -E '^(CMAKE_HOME_DIRECTORY|CMAKE_INSTALL_PREFIX):' "$gmsh_build/CMakeCache.txt"
```

Apply the one-line change once from the source tree, then build and install.

```bash
patch --forward -d "$gmsh_src" -p1 <<'PATCH'
--- a/contrib/bamg/bamglib/Mesh2.cpp
+++ b/contrib/bamg/bamglib/Mesh2.cpp
@@ -721,7 +721,7 @@
     else { // next triangle by  adjacent by edge ocut
       deti = dt[i];
       detj = dt[j];
-      Real4 dij = detj-deti;
+      Real8 dij = detj-deti;
       ba[i] =  detj/dij;
       ba[j] = -deti/dij;
       ba[3-i-j ] = 0;
PATCH
cmake --build "$gmsh_build" --target shared && cmake --install "$gmsh_build"
```

From the run directory, use `ldd ./MHDG-NGammaTiTeNeutral-parall-2D | grep libgmsh`
(substitute your executable name) to check which library the run will load.
When it resolves to the installation just updated, the next launch of the
same dynamically linked MHDG executable picks up the change.

## Gradient-length sizing

Set `evaluator=3` or `4` and a positive `gradient_spacing_ratio` ($\eta$) to size a mesh from the
selected checkpoint gradients. The target along the steep direction is
$h=p\,\eta/\sqrt{\lambda_{\max}}$, where $p$ is the requested polynomial
degree and $\lambda_{\max}$ is the largest eigenvalue of the summed vertex
tensor before normalization. For P8, $\eta=0.1$ requests $0.8L$ for
a local gradient length $L$. `align_mesh` independently selects the shape.

With `shockcp_adapt=1`, each cell marked on the current iterate also requests
$h_K/2$ at its three corners. Each vertex takes the smaller of its gradient
width and the smallest incident request. With `shockcp_adapt=2` this also applies to cells sharing a
vertex with a marked cell. Other vertices can coarsen. With `shockcp_adapt=0`
mode 3 uses the gradient width alone.

Mode 4 also computes the reconstruction estimator using `param_est` and
`tol_est`. At each vertex it takes the smallest of the gradient width, the
average estimator width of the adjacent triangles, and any indicator cut.
The three field lists (`gradient_fields`, `param_est`, and `n_quant_ind`)
are independent. With `shockcp_adapt=0`, gradient and estimator widths
still compete. Modes 0, 1 and 2 ignore the spacing ratio. The usual remesh
triggers apply.

At a vertex the gradient width reaches its maximum when the selected fields
vary sufficiently slowly. In the exactly uniform case the averaged tensor
has zero largest eigenvalue, so the gradients make no refinement request.
There is no flatness threshold. Weaker relative gradients permit coarsening
at the next remesh, subject to any incident indicator request.

## Projection near curved walls

When a new point on the curved CAD wall lies outside the donor mesh,
projection can reuse the value at the closest point in the old mesh.
`projection_recovery_distance_ratio` bounds that gap as a fraction of the
shortest corner edge of the nearest donor triangle. The reference decks
set 0.03. If the setting is omitted, the solver uses 0.05.
For a linear donor along a curved wall, use the measured chord-to-wall gap
relative to that edge length to choose a case-specific value.

## Positivity after mesh transfer

For 2D Ti/Te triangles, `limit_transfer = .true.` corrects undershoots after
interpolation. This is enabled by default for these models. For a transferred field $U$ with cell mean
$\bar U$, the correction is

$$
U_{\mathrm{new}} = \bar U + \theta (U-\bar U), \qquad 0 \le \theta \le 1.
$$

A factor of one keeps the field as projected. A smaller factor reduces its
variation and scales its HDG gradient by the same amount. The transferred
mean is preserved, with radius weighting in axisymmetry.

The normalized plasma state is $(n_e,\Gamma_\parallel,n_e E_i,n_e E_e)$,
with $\Gamma_\parallel=n_e u_\parallel$. To keep $n_e$ and $T_i$ positive,
the first three fields share a factor. Throughout the triangle they must satisfy

$$
n_e>0, \qquad n_e E_i-\frac{\Gamma_\parallel^2}{2n_e}>0.
$$

The scalar transfer check requires $n_e E_e\geq 0$ and, with
`check_neutral_positivity = .true.` in `NUMER_LST`, $n_n\geq 0$.
Each field has its own factor. A zero lower bound passes without damping.
The electron energy cell mean must be positive. Neutral density may be zero
throughout a cell. Bernstein coefficients bound each field because the
polynomial is a weighted average of them with nonnegative weights summing
to one. When the bound is inconclusive, the
limiter subdivides the triangle up to four times before
reducing the variation about the cell mean. A negative neutral
mean cannot be repaired by a mean-preserving correction.

## Velocity estimator normalization

In a 2D temperature model, set `velocity_local_sound = .true.` in
`ADAPT_LST` to scale the parallel-velocity reconstruction error (field 2)
by the local RMS sound speed. On each element the estimator uses
$\sqrt{\int_K (u_\parallel^*-u_\parallel)^2\,dA / \int_K c_s^2\,dA}$.
The sound speed comes from the current conservative solution at volume
quadrature points. Both integrals use geometric area in axisymmetric runs too.

The default is `.false.`, so `difference` controls every selected field.
Enabling this option overrides `difference` only for velocity in `param_est`.

## Element-count limit

```fortran
&ADAPT_LST
    ! Other adaptivity settings for the case ...
    max_elements = 0    ! Global adaptive element cap; 0 = unlimited
/
```

`max_elements` in `ADAPT_LST` optionally limits the global triangle count of
each mesh generated by adaptivity. The default cap is 30,000. Set `max_elements = 0`
for unlimited size. Negative values are rejected. Boundary elements, high-order
nodes and MPI ghosts do not count. A candidate exactly at the cap is allowed.
The check follows Gmsh's 2D generation, before high-order elevation, saving or
installing the candidate. It does not limit Gmsh's temporary generation memory
or validate the initial/restart mesh size.

An oversized candidate during Newton (including divergence, oscillation and
restart-triggered adaptation) returns a recoverable failure through the existing
timestep controller. With reduction enabled, the accepted state is restored and
the interval is halved, subject to `dt_min`. Otherwise the run stops. Halving
does not guarantee that the spatial resolution requirement will decrease.
Periodic `time_adapt` remeshing takes place after step acceptance and stops on
an oversized candidate, including in moving-equilibrium runs; it does not
retroactively retry an accepted step. Legacy frame-based runs also stop.
The cap does nothing when adaptivity is inactive.

With a cap enabled, solver fields and matrices are retained while Gmsh
generates the candidate, so rejection can leave the current mesh usable.
Unlimited runs retain the existing early memory release.

For timestep modes, reduction settings and lower bounds, see
[physical time stepping](../simulation/time-stepping.md#failure-recovery).

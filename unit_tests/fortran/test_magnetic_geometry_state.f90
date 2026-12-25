PROGRAM test_magnetic_geometry_state
  USE, INTRINSIC :: ieee_arithmetic, ONLY: ieee_is_finite
  USE magnetic_topology
  USE magnetic_geometry_state
  IMPLICIT NONE

  CALL test_canonical_field_fit()
  CALL test_mesh_field_fit()
  CALL test_flux_derived_toroidal_current()
  CALL test_weighted_current_square()
  CALL test_toroidal_current_sign_fit()
  CALL test_cocos_reconstruction()
  CALL test_shared_flux_direction()
  CALL test_exact_cache_and_refresh()
  WRITE (*, '(A)') 'magnetic geometry state checks: PASS'

CONTAINS

  SUBROUTINE test_shared_flux_direction()
    REAL*8 :: b(1,3), reversed(1,3), dx(1,2), shape_derivative(1,2)
    REAL*8 :: dshape_dr(3,1), dshape_dz(3,1)
    REAL*8 :: flux(2), normal(2), tangent(2), before(2), target

    ! Oblique face with increasing flux, negative toroidal field and non-unit scales.
    dx(1,:) = [3.d0,4.d0]
    tangent = dx(1,:)/5.d0
    normal = [tangent(2),-tangent(1)]
    shape_derivative(1,:) = [-0.5d0,0.5d0]
    flux = [10.d0,14.d0]
    b(1,:) = [0.1d0,-0.2d0,-0.9d0]
    before = b(1,1:2)
    reversed = b
    CALL apply_face_flux_direction(b,[2.d0],[3.d0],dx,shape_derivative,flux,0.5d0)
    CALL apply_face_flux_direction(reversed,[2.d0],[3.d0],-dx,shape_derivative,flux(2:1:-1)+64.d0,0.5d0)
    CALL assert_true(ALL(ieee_is_finite(b)) .AND. ALL(ieee_is_finite(reversed)), 'finite face directions')
    target = -0.5d0*2.d0/(3.d0*2.d0*5.d0)
    CALL assert_close(DOT_PRODUCT(b(1,1:2),normal),target,1.d-14,'shared flux normal')
    CALL assert_close(DOT_PRODUCT(b(1,1:2)-before,tangent),0.d0,1.d-14,'preserve face tangent')
    CALL assert_close(MAXVAL(ABS(b-reversed)),0.d0,1.d-14,'orientation and flux offset')
    CALL assert_close(NORM2(b(1,:)),1.d0,1.d-14,'unit face direction')
    CALL assert_true(b(1,3)<0.d0,'toroidal sign')

    ! Triangles share the edge (6,8); their third vertices lie on opposite sides.
    ! Adding a constant to the neighbor flux leaves the common edge derivative unchanged.
    dshape_dr(:,1) = [0.10d0,0.06d0,-0.16d0]
    dshape_dz(:,1) = [-0.20d0,0.08d0,0.12d0]
    CALL apply_volume_flux_direction(b,[2.d0],[3.d0],dshape_dr,dshape_dz,[10.d0,14.d0,-1.d0],0.5d0)
    dshape_dr(:,1) = [-0.22d0,0.06d0,0.16d0]
    dshape_dz(:,1) = [0.04d0,0.08d0,-0.12d0]
    CALL apply_volume_flux_direction(reversed,[2.d0],[3.d0],dshape_dr,dshape_dz,[10.d0,14.d0,26.d0]+64.d0,0.5d0)
    CALL assert_close(DOT_PRODUCT(b(1,1:2),normal),target,1.d-14,'volume matches face normal')
    CALL assert_close(DOT_PRODUCT(reversed(1,1:2),normal),target,1.d-14,'neighbor matches face normal')
    CALL assert_close(DOT_PRODUCT(reversed(1,1:2)-b(1,1:2),tangent),0.5d0/6.d0,1.d-14,'volume tangent jump')
  END SUBROUTINE test_shared_flux_direction

  SUBROUTINE test_cocos_reconstruction()
    TYPE(equilibrium_geometry_t) :: geometry
    TYPE(poloidal_field_fit_t) :: field_fit, reference_field
    TYPE(toroidal_current_comparison_t) :: current_fit, reference_current
    INTEGER, PARAMETER :: b_sign(8) = [-1,1,1,-1,-1,1,1,-1]
    INTEGER, PARAMETER :: j_sign(8) = [-1,-1,1,1,-1,-1,1,1]
    REAL*8 :: r(31), z(29), psi(29,31), br(29,31), bz(29,31)
    REAL*8 :: alpha_b, alpha_j, k, scale
    INTEGER, ALLOCATABLE :: cocos
    INTEGER :: index, offset, ierr, h, have_b, have_j, have_c
    LOGICAL :: conflict, should_resolve
    CHARACTER(LEN=256) :: message

    CALL fill_circular_flux(2.d0, r, z, psi)
    CALL geometry%init(r, z, psi, ierr, message)
    CALL assert_ok(ierr, message)
    k = 1.d0/(2.d0*ACOS(-1.d0))
    DO offset = 0, 10, 10
       scale = 1.d0
       IF (offset == 10) scale = k
       DO index = 1, 8
          CALL cocos_coefficients(index+offset, alpha_b, alpha_j, h, ierr)
          CALL assert_ok(ierr, 'COCOS lookup failed')
          CALL assert_close(alpha_b, b_sign(index)*scale, 1.d-14, 'COCOS B coefficient')
          CALL assert_close(alpha_j, j_sign(index)*scale, 1.d-14, 'COCOS J coefficient')
          CALL assert_true(h == b_sign(index)*j_sign(index), 'COCOS cylindrical handedness')
          CALL fill_poloidal_field(geometry, r, z, alpha_b, br, bz)
          CALL fit_poloidal_field_scale(geometry, br, bz, 1.d0, field_fit)
          CALL fit_toroidal_current_scale(4.d0, 4.d0*alpha_j**2, 4.d0*alpha_j, alpha_b, current_fit)
          CALL assert_close(field_fit%applied_alpha, alpha_b, 1.d-14, 'COCOS fitted B coefficient')
          CALL assert_close(current_fit%applied_alpha, alpha_j, 1.d-14, 'COCOS fitted J coefficient')
          CALL assert_close(current_fit%core_relative_l2, 0.d0, 1.d-7, 'COCOS current residual')
       ENDDO
    ENDDO
    CALL cocos_coefficients(10, alpha_b, alpha_j, h, ierr)
    CALL assert_true(ierr /= 0, 'invalid COCOS accepted')

    CALL fill_poloidal_field(geometry, r, z, k, br, bz)
    CALL fit_poloidal_field_scale(geometry, br, bz, 1.d0, reference_field)
    CALL fit_toroidal_current_scale(4.d0, 4.d0*k*k, -4.d0*k, k, reference_current)
    DO have_b = 0, 1
       DO have_j = 0, 1
          DO have_c = 0, 1
             field_fit = poloidal_field_fit_t()
             current_fit = toroidal_current_comparison_t()
             IF (have_b == 1) field_fit = reference_field
             IF (have_j == 1) current_fit = reference_current
             IF (have_c == 1) cocos = 12
             CALL resolve_flux_coefficients(field_fit, current_fit, .TRUE., cocos, &
                  alpha_b, alpha_j, conflict, ierr)
             should_resolve = have_c == 1 .OR. (have_b == 1 .AND. have_j == 1)
             CALL assert_true((ierr == 0) .EQV. should_resolve, 'reference/metadata decision table')
             IF (should_resolve) THEN
                CALL assert_close(alpha_b, k, 1.d-14, 'resolved B coefficient')
                CALL assert_close(alpha_j, -k, 1.d-14, 'resolved J coefficient')
                CALL assert_true(.NOT. conflict, 'coherent metadata reported conflicting')
                CALL assert_close(field_fit%applied_alpha, k, 1.d-14, 'resolved field metadata')
                CALL assert_true(field_fit%is_valid .EQV. (have_b == 1), 'COCOS fallback reported as reference fit')
             ENDIF
             IF (ALLOCATED(cocos)) DEALLOCATE(cocos)
          ENDDO
       ENDDO
    ENDDO
    cocos = 3
    CALL resolve_flux_coefficients(reference_field, reference_current, .TRUE., cocos, &
         alpha_b, alpha_j, conflict, ierr)
    CALL assert_ok(ierr, 'conflicting metadata must not override references')
    CALL assert_true(conflict, 'metadata mismatch was not reported')
    CALL assert_close(alpha_b, k, 1.d-14, 'reference B wins over metadata')
    CALL assert_close(alpha_j, -k, 1.d-14, 'reference J wins over metadata')
    ! A single reference supplies its measured normalization; COCOS supplies handedness.
    CALL resolve_flux_coefficients(reference_field, toroidal_current_comparison_t(), .TRUE., cocos, &
         alpha_b, alpha_j, conflict, ierr)
    CALL assert_ok(ierr, 'one reference plus conflicting COCOS')
    CALL assert_close(alpha_j, k, 1.d-14, 'missing current inherits measured normalization')
    DEALLOCATE(cocos)
    CALL fit_toroidal_current_scale(4.d0, 4.d0, 4.d0, k, current_fit)
    CALL resolve_flux_coefficients(reference_field, current_fit, .TRUE., cocos, &
         alpha_b, alpha_j, conflict, ierr)
    CALL assert_ok(ierr, 'different inferred magnitudes must remain usable')
    CALL assert_close(alpha_b, k, 1.d-14, 'independent B magnitude')
    CALL assert_close(alpha_j, 1.d0, 1.d-14, 'independent J magnitude')
    CALL resolve_flux_coefficients(reference_field, toroidal_current_comparison_t(), .FALSE., cocos, &
         alpha_b, alpha_j, conflict, ierr)
    CALL assert_ok(ierr, 'inactive ohmic source must not require current metadata')
  END SUBROUTINE test_cocos_reconstruction

  SUBROUTINE test_canonical_field_fit()
    TYPE(equilibrium_geometry_t) :: geometry
    TYPE(poloidal_field_fit_t) :: fit
    INTEGER, PARAMETER :: nr = 31, nz = 29
    REAL*8, PARAMETER :: r0 = 2.d0
    REAL*8 :: canonical_alpha(4)
    REAL*8 :: r(nr), z(nz), psi(nz, nr), br(nz, nr), bz(nz, nr)
    REAL*8 :: psi_value, psi_r, psi_z, perturbation
    INTEGER :: ir, iz, ierr, icandidate
    CHARACTER(LEN=256) :: message

    CALL fill_circular_flux(r0, r, z, psi)
    CALL geometry%init(r, z, psi, ierr, message)
    CALL assert_ok(ierr, message)
    canonical_alpha = (/1.d0, -1.d0, 1.d0/(2.d0*ACOS(-1.d0)), &
         -1.d0/(2.d0*ACOS(-1.d0))/)
    DO icandidate = 1, SIZE(canonical_alpha)
       CALL fill_poloidal_field(geometry, r, z, canonical_alpha(icandidate), br, bz)
       CALL fit_poloidal_field_scale(geometry, br, bz, 1.d0, fit)
       CALL assert_true(fit%is_valid, 'canonical field fit is invalid')
       CALL assert_close(fit%alpha, canonical_alpha(icandidate), 2.d-13, &
            'unconstrained canonical alpha')
       CALL assert_close(fit%applied_alpha, canonical_alpha(icandidate), 2.d-13, &
            'applied canonical alpha')
       CALL assert_true(fit%convention_id == icandidate, 'canonical convention ID')
       CALL assert_close(fit%applied_relative_rms, 0.d0, 2.d-13, &
            'exact applied field residual')
    ENDDO

    CALL fill_poloidal_field(geometry, r, z, 0.8d0, br, bz)
    CALL fit_poloidal_field_scale(geometry, br, bz, 1.d0, fit)
    CALL assert_close(fit%alpha, 0.8d0, 2.d-13, 'noncanonical field fit')
    CALL assert_close(fit%applied_alpha, 1.d0, 2.d-13, &
         'nearest canonical field convention')
    CALL assert_close(fit%canonical_relative_difference, 0.2d0, 2.d-13, &
         'noncanonical alpha distance')
    CALL assert_close(fit%applied_relative_rms, 0.25d0, 2.d-13, &
         'noncanonical applied residual')

    CALL fill_poloidal_field(geometry, r, z, canonical_alpha(4), br, bz)
    DO ir = 1, nr
       DO iz = 1, nz
          perturbation = 0.01d0*SIN(0.7d0*REAL(ir) + 0.3d0*REAL(iz))
          br(iz, ir) = br(iz, ir)*(1.d0 + perturbation)
          bz(iz, ir) = bz(iz, ir)*(1.d0 - perturbation)
       ENDDO
    ENDDO
    CALL fit_poloidal_field_scale(geometry, br, bz, 1.d0, fit)
    CALL assert_true(fit%is_valid, 'percent-perturbed field fit is invalid')
    CALL assert_close(fit%alpha, canonical_alpha(4), 2.d-4, &
         'percent-perturbed fit scale')
    CALL assert_close(fit%applied_alpha, canonical_alpha(4), 2.d-13, &
         'percent-perturbed applied alpha')
    CALL assert_true(fit%relative_rms > 1.d-3 .AND. fit%relative_rms < 0.02d0, &
         'percent-perturbed field residual')
    br = 0.d0
    bz = 0.d0
    CALL fit_poloidal_field_scale(geometry, br, bz, 1.d0, fit)
    CALL assert_true(.NOT. fit%is_valid, 'zero reference field produced a valid scale fit')
  END SUBROUTINE test_canonical_field_fit

  SUBROUTINE test_mesh_field_fit()
    USE, INTRINSIC :: ieee_exceptions, ONLY: ieee_divide_by_zero, ieee_get_flag, ieee_set_flag
    TYPE(equilibrium_geometry_t) :: geometry
    TYPE(poloidal_field_fit_t) :: fit
    REAL*8 :: r(17), z(17), psi(17,17), br(17,17), bz(17,17)
    REAL*8 :: xy(8,2)
    INTEGER :: faces(8,2), ierr
    CHARACTER(LEN=256) :: message
    LOGICAL :: inside(17,17), divided_by_zero

    CALL fill_circular_flux(2.d0, r, z, psi)
    CALL geometry%init(r, z, psi, ierr, message)
    CALL assert_ok(ierr, message)
    ! Both square loops have the same orientation. The inner one is a hole.
    xy(:,1) = [1.45d0,2.55d0,2.55d0,1.45d0,1.85d0,2.15d0,2.15d0,1.85d0]
    xy(:,2) = [-0.55d0,-0.55d0,0.55d0,0.55d0,-0.15d0,-0.15d0,0.15d0,0.15d0]
    faces(:,1) = [1,2,3,4,5,6,7,8]
    faces(:,2) = [2,3,4,1,6,7,8,5]
    CALL ieee_set_flag(ieee_divide_by_zero, .FALSE.)
    CALL grid_inside_boundary(r, z, xy, faces, [-1.d0,1.d0], inside)
    CALL ieee_get_flag(ieee_divide_by_zero, divided_by_zero)
    CALL assert_true(.NOT. divided_by_zero, 'horizontal wall segments must not divide by zero')
    CALL assert_true(COUNT(inside)==112 .AND. .NOT.ANY(inside(8:10,8:10)), 'mesh cutout')

    CALL fill_poloidal_field(geometry, r, z, 1.d0, br, bz)
    ! Exterior values would also swamp the near-null threshold if included.
    WHERE (.NOT. inside)
       br = -1.d9*br
       bz = -1.d9*bz
    END WHERE
    CALL fit_poloidal_field_scale(geometry, br, bz, 1.d0, fit, inside)
    CALL assert_true(fit%is_valid .AND. fit%sample_count==112, 'in-mesh reference samples')
    CALL assert_close(fit%applied_alpha, 1.d0, 1.d-13, 'in-mesh convention')
    CALL assert_close(fit%applied_relative_rms, 0.d0, 1.d-7, 'in-mesh RMS')
    bz(5:7,:) = -bz(5:7,:)
    CALL fit_poloidal_field_scale(geometry, br, bz, 1.d0, fit, inside)
    CALL assert_true(fit%is_valid .AND. fit%applied_relative_rms>0.25d0, 'in-mesh mismatch')
    CALL assert_true(.NOT.fit%full_grid_fallback, 'bad fit must not trigger fallback')
    CALL fill_poloidal_field(geometry, r, z, -1.d0, br, bz)
    inside = .FALSE.
    inside(5,5:8) = .TRUE.
    CALL fit_poloidal_field_scale(geometry, br, bz, 1.d0, fit, inside)
    CALL assert_true(.NOT.fit%full_grid_fallback .AND. fit%sample_count==4, 'four samples suffice')
    inside(5,8) = .FALSE.
    CALL fit_poloidal_field_scale(geometry, br, bz, 1.d0, fit, inside)
    CALL assert_true(fit%is_valid .AND. fit%full_grid_fallback, 'sparse mesh uses full grid')
    CALL assert_close(fit%applied_alpha, -1.d0, 1.d-13, 'fallback convention')
  END SUBROUTINE test_mesh_field_fit

  SUBROUTINE test_flux_derived_toroidal_current()
    TYPE(equilibrium_geometry_t) :: geometry
    INTEGER, PARAMETER :: nr = 31, nz = 29
    REAL*8, PARAMETER :: r0 = 2.d0, r_eval = 2.2d0, z_eval = 0.1d0
    REAL*8, PARAMETER :: length_scale = 2.d0
    REAL*8 :: r(nr), z(nz), psi(nz, nr), jtor, expected, alpha
    REAL*8 :: mu0, grad_shafranov_psi
    INTEGER :: ierr, ir
    LOGICAL :: is_valid
    CHARACTER(LEN=256) :: message

    CALL fill_circular_flux(r0, r, z, psi)
    ! psi = (R - R0)^2 + 3 Z^2 gives distinct radial and vertical curvatures.
    DO ir = 1, nr
       psi(:, ir) = psi(:, ir) + 2.d0*z**2
    ENDDO
    CALL geometry%init(r, z, psi, ierr, message)
    CALL assert_ok(ierr, message)
    alpha = 1.d0/(2.d0*ACOS(-1.d0))
    mu0 = 4.d-7*ACOS(-1.d0)
    grad_shafranov_psi = 8.d0 - 2.d0*(r_eval - r0)/r_eval
    expected = -alpha*grad_shafranov_psi/ &
         (mu0*r_eval*length_scale**3)

    CALL evaluate_flux_derived_toroidal_current(geometry, r_eval, z_eval, &
         length_scale, alpha, jtor, is_valid)
    CALL assert_true(is_valid, 'flux-derived toroidal current is invalid')
    CALL assert_close(jtor, expected, 2.d-10*ABS(expected), &
         'flux-derived toroidal current')

    CALL evaluate_flux_derived_toroidal_current(geometry, r_eval, z_eval, &
         length_scale, -alpha, jtor, is_valid)
    CALL assert_close(jtor, -expected, 2.d-10*ABS(expected), &
         'reversed-alpha toroidal current')
  END SUBROUTINE test_flux_derived_toroidal_current

  SUBROUTINE test_weighted_current_square()
    REAL*8 :: x
    CALL assert_close(weighted_current_square(0.25d0,-4.d0), 4.d0, 0.d0, 'ordinary current')
    CALL assert_close(weighted_current_square(0.25d0,1.d-278), 0.d0, 0.d0, 'outside-core tail')
    x = SQRT(TINY(1.d0))
    CALL assert_close(weighted_current_square(1.d0,x), TINY(x), 0.d0, 'smallest normal square')
    CALL assert_close(weighted_current_square(0.5d0,x), 0.d0, 0.d0, 'underflow after weighting')
    CALL assert_close(weighted_current_square(4.d0,x/2), TINY(x), 0.d0, 'representable weighted square')
  END SUBROUTINE test_weighted_current_square

  SUBROUTINE test_toroidal_current_sign_fit()
    TYPE(toroidal_current_comparison_t) :: fit

    CALL fit_toroidal_current_sign(4.d0, 4.d0, -4.d0, fit)
    CALL assert_true(fit%is_valid, 'negative Jtor sign fit is invalid')
    CALL assert_true(fit%applied_sign == -1, 'negative Jtor sign selection')
    CALL assert_close(fit%core_raw_relative_l2, 2.d0, 1.d-14, &
         'raw negative-sign Jtor residual')
    CALL assert_close(fit%core_relative_l2, 0.d0, 1.d-14, &
         'applied negative-sign Jtor residual')
    CALL assert_close(fit%core_best_scale, 1.d0, 1.d-14, &
         'applied negative-sign Jtor scale')

    CALL fit_toroidal_current_sign(9.d0, 4.d0, 6.d0, fit)
    CALL assert_true(fit%applied_sign == 1, 'positive Jtor sign selection')
    CALL assert_close(fit%core_norm_ratio, 1.5d0, 1.d-14, &
         'positive-sign Jtor norm ratio')
    CALL assert_close(fit%core_best_scale, 2.d0/3.d0, 1.d-14, &
         'positive-sign Jtor scale')
  END SUBROUTINE test_toroidal_current_sign_fit

  SUBROUTINE fill_poloidal_field(geometry, r, z, alpha, br, bz)
    TYPE(equilibrium_geometry_t), INTENT(IN) :: geometry
    REAL*8, INTENT(IN) :: r(:), z(:), alpha
    REAL*8, INTENT(OUT) :: br(:, :), bz(:, :)
    REAL*8 :: psi_value, psi_r, psi_z
    INTEGER :: ir, iz

    DO ir = 1, SIZE(r)
       DO iz = 1, SIZE(z)
          CALL geometry%evaluate_flux(r(ir), z(iz), psi_value, psi_r, psi_z)
          br(iz, ir) = -alpha*psi_z/r(ir)
          bz(iz, ir) =  alpha*psi_r/r(ir)
       ENDDO
    ENDDO
  END SUBROUTINE fill_poloidal_field

  SUBROUTINE test_exact_cache_and_refresh()
    TYPE(equilibrium_geometry_t) :: geometry
    TYPE(magnetic_geometry_cache_t) :: cache
    INTEGER, PARAMETER :: nr = 41, nz = 41
    REAL*8, PARAMETER :: r0 = 2.d0, a = 0.5d0
    REAL*8 :: r(nr), z(nz), psi(nz, nr), wall(4, 2), wall_ref(2)
    REAL*8 :: nodes(4, 2), volume_shape(1, 4), face_shape(1, 2)
    INTEGER :: wall_faces(4, 2), elements(1, 4), face_nodes(4, 2)
    INTEGER :: ierr, generation
    CHARACTER(LEN=256) :: message

    CALL fill_circular_flux(r0, r, z, psi)
    wall(1, :) = (/r0 - a, -0.7d0/)
    wall(2, :) = (/r0 + 0.7d0, -0.7d0/)
    wall(3, :) = (/r0 + 0.7d0,  0.7d0/)
    wall(4, :) = (/r0 - a,  0.7d0/)
    wall_faces = RESHAPE((/1, 2, 2, 3, 3, 4, 4, 1/), SHAPE(wall_faces), ORDER=(/2, 1/))
    wall_ref = (/-1.d0, 1.d0/)
    CALL geometry%init(r, z, psi, ierr, message)
    CALL assert_ok(ierr, message)
    CALL geometry%analyze(1.02d0*a*a, wall, wall_faces, wall_ref, ierr, message)
    CALL assert_ok(ierr, message)

    nodes(1, :) = (/r0 - 0.25d0, -0.25d0/)
    nodes(2, :) = (/r0 + 0.25d0, -0.25d0/)
    nodes(3, :) = (/r0 + 0.25d0,  0.25d0/)
    nodes(4, :) = (/r0 - 0.25d0,  0.25d0/)
    elements(1, :) = (/1, 2, 3, 4/)
    face_nodes(1, :) = (/1, 2/)
    face_nodes(2, :) = (/2, 3/)
    face_nodes(3, :) = (/3, 4/)
    face_nodes(4, :) = (/4, 1/)
    volume_shape(1, :) = 0.25d0
    face_shape(1, :) = 0.5d0

    CALL cache%build(geometry, nodes, elements, volume_shape, face_nodes, face_shape)
    CALL assert_true(cache%is_initialized, 'geometry cache was not initialized')
    CALL assert_close(cache%nodal_rho(1), SQRT(0.5d0), 2.d-5, &
         'exact nodal rho')
    CALL assert_close(cache%volume_rho(1, 1), 0.d0, 2.d-8, &
         'exact volume-quadrature rho')
    CALL assert_close(cache%face_rho(1, 1, 1), 0.5d0, 2.d-5, &
         'exact face-quadrature rho')
    CALL assert_true(ALL(cache%nodal_region == magnetic_region_core), &
         'nodal topology regions')
    generation = cache%generation
    CALL cache%build(geometry, nodes, elements, volume_shape, face_nodes, face_shape)
    CALL assert_true(cache%generation == generation + 1, &
         'cache generation did not advance on refresh')
    CALL assert_true(cache%equilibrium_generation == geometry%generation, &
         'cache/equilibrium generation mismatch')
  END SUBROUTINE test_exact_cache_and_refresh

  SUBROUTINE fill_circular_flux(r0, r, z, psi)
    REAL*8, INTENT(IN) :: r0
    REAL*8, INTENT(OUT) :: r(:), z(:), psi(:, :)
    INTEGER :: ir, iz

    DO ir = 1, SIZE(r)
       r(ir) = r0 - 0.8d0 + 1.6d0*REAL(ir - 1)/REAL(SIZE(r) - 1)
    ENDDO
    DO iz = 1, SIZE(z)
       z(iz) = -0.8d0 + 1.6d0*REAL(iz - 1)/REAL(SIZE(z) - 1)
    ENDDO
    DO ir = 1, SIZE(r)
       DO iz = 1, SIZE(z)
          psi(iz, ir) = (r(ir) - r0)**2 + z(iz)**2
       ENDDO
    ENDDO
  END SUBROUTINE fill_circular_flux

  SUBROUTINE assert_ok(ierr, message)
    INTEGER, INTENT(IN) :: ierr
    CHARACTER(LEN=*), INTENT(IN) :: message
    IF (ierr /= 0) THEN
       WRITE (*, '(A,I0,2A)') 'FAIL(', ierr, '): ', TRIM(message)
       ERROR STOP 1
    ENDIF
  END SUBROUTINE assert_ok

  SUBROUTINE assert_close(value, expected, tolerance, label)
    REAL*8, INTENT(IN) :: value, expected, tolerance
    CHARACTER(LEN=*), INTENT(IN) :: label
    IF (.NOT. ieee_is_finite(value) .OR. .NOT. ieee_is_finite(expected) .OR. &
         ABS(value - expected) > tolerance) THEN
       WRITE (*, '(3A,3ES16.7)') 'FAIL: ', TRIM(label), ': ', &
            value, expected, tolerance
       ERROR STOP 1
    ENDIF
  END SUBROUTINE assert_close

  SUBROUTINE assert_true(condition, label)
    LOGICAL, INTENT(IN) :: condition
    CHARACTER(LEN=*), INTENT(IN) :: label
    IF (.NOT. condition) THEN
       WRITE (*, '(2A)') 'FAIL: ', TRIM(label)
       ERROR STOP 1
    ENDIF
  END SUBROUTINE assert_true

END PROGRAM test_magnetic_geometry_state

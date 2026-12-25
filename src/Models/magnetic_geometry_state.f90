MODULE magnetic_geometry_state
  USE, INTRINSIC :: ieee_arithmetic, ONLY: ieee_is_finite
  USE prec_const, ONLY: PI
  USE magnetic_topology, ONLY: equilibrium_geometry_t
  IMPLICIT NONE

  PRIVATE

  INTEGER, PARAMETER :: min_fit_samples = 4
  REAL*8, PARAMETER :: near_null_fraction = 1.d-6
  REAL*8, PARAMETER :: restart_comparison_tolerance = 1.d-6
  REAL*8, PARAMETER :: vacuum_permeability = 4.d-7*PI
  REAL*8, PARAMETER :: coefficient_tolerance = 1.d-6
  REAL*8, PARAMETER :: canonical_flux_coefficients(4) = &
       [1.d0, -1.d0, 1.d0/(2.d0*PI), -1.d0/(2.d0*PI)]
  INTEGER, PARAMETER, PUBLIC :: field_alpha_plus_one = 1
  INTEGER, PARAMETER, PUBLIC :: field_alpha_minus_one = 2
  INTEGER, PARAMETER, PUBLIC :: field_alpha_plus_inverse_two_pi = 3
  INTEGER, PARAMETER, PUBLIC :: field_alpha_minus_inverse_two_pi = 4

  TYPE, PUBLIC :: poloidal_field_fit_t
     LOGICAL :: full_grid_fallback = .FALSE.
     LOGICAL :: is_valid = .FALSE.
     REAL*8 :: alpha = 0.d0
     REAL*8 :: relative_rms = HUGE(0.d0)
     REAL*8 :: applied_alpha = 0.d0
     REAL*8 :: applied_relative_rms = HUGE(0.d0)
     REAL*8 :: canonical_relative_difference = HUGE(0.d0)
     INTEGER :: convention_id = 0
     INTEGER :: sample_count = 0
  END TYPE poloidal_field_fit_t

  TYPE, PUBLIC :: toroidal_current_comparison_t
     LOGICAL :: is_valid = .FALSE.
     INTEGER :: applied_sign = 1
     REAL*8 :: alpha = 0.d0, applied_alpha = 0.d0
     REAL*8 :: core_raw_relative_l2 = 0.d0
     REAL*8 :: core_relative_l2 = 0.d0
     REAL*8 :: core_norm_ratio = 0.d0
     REAL*8 :: core_best_scale = 0.d0
     REAL*8 :: stored_outside_core_relative_l2 = 0.d0
     INTEGER :: core_sample_count = 0
     INTEGER :: outside_sample_count = 0
  END TYPE toroidal_current_comparison_t

  TYPE, PUBLIC :: magnetic_geometry_cache_t
     LOGICAL :: is_initialized = .FALSE.
     INTEGER :: generation = 0
     INTEGER :: equilibrium_generation = 0
     REAL*8, ALLOCATABLE :: nodal_psi_normalized(:)
     REAL*8, ALLOCATABLE :: nodal_rho(:)
     REAL*8, ALLOCATABLE :: nodal_normal(:, :)
     INTEGER, ALLOCATABLE :: nodal_region(:)
     REAL*8, ALLOCATABLE :: volume_psi_normalized(:, :)
     REAL*8, ALLOCATABLE :: volume_rho(:, :)
     REAL*8, ALLOCATABLE :: volume_normal(:, :, :)
     INTEGER, ALLOCATABLE :: volume_region(:, :)
     REAL*8, ALLOCATABLE :: face_psi_normalized(:, :, :)
     REAL*8, ALLOCATABLE :: face_rho(:, :, :)
     REAL*8, ALLOCATABLE :: face_normal(:, :, :, :)
     INTEGER, ALLOCATABLE :: face_region(:, :, :)
   CONTAINS
     PROCEDURE :: build => magnetic_geometry_cache_build
     PROCEDURE :: clear => magnetic_geometry_cache_clear
  END TYPE magnetic_geometry_cache_t

  TYPE(equilibrium_geometry_t), SAVE, PUBLIC :: magnetic_equilibrium
  TYPE(magnetic_geometry_cache_t), SAVE, PUBLIC :: magnetic_geometry_cache
  TYPE(poloidal_field_fit_t), SAVE, PUBLIC :: poloidal_field_fit
  TYPE(toroidal_current_comparison_t), SAVE, PUBLIC :: toroidal_current_comparison
  LOGICAL, SAVE, PUBLIC :: toroidal_current_from_flux = .FALSE.

  LOGICAL, SAVE :: restart_reference_is_present = .FALSE.
  REAL*8, SAVE :: restart_psi_lcfs = 0.d0
  REAL*8, SAVE :: restart_r_axis = 0.d0
  REAL*8, SAVE :: restart_z_axis = 0.d0
  REAL*8, SAVE :: restart_a_minor = 0.d0

  PUBLIC :: apply_volume_flux_direction, apply_face_flux_direction
  PUBLIC :: poloidal_field_from_gradient, impose_face_flux
  PUBLIC :: fit_poloidal_field_scale
  PUBLIC :: cocos_coefficients, resolve_flux_coefficients
  PUBLIC :: fit_toroidal_current_scale, weighted_current_square
  PUBLIC :: fit_toroidal_current_sign
  PUBLIC :: evaluate_flux_derived_toroidal_current
  PUBLIC :: reset_magnetic_geometry_state
  PUBLIC :: set_restart_geometry_reference
  PUBLIC :: compare_restart_geometry

CONTAINS

  ! Complete the unit vector using the sign of the interpolated toroidal field.
  SUBROUTINE complete_flux_direction(b)
    REAL*8, INTENT(INOUT) :: b(:,:)
    REAL*8 :: toroidal_squared(SIZE(b,1))

    toroidal_squared = 1.d0 - b(:,1)**2 - b(:,2)**2
    IF (ANY(toroidal_squared < -64.d0*EPSILON(1.d0))) &
         ERROR STOP 'field_direction_from_element_flux: reconstructed poloidal field exceeds interpolated field magnitude'
    b(:,3) = SIGN(SQRT(MAX(0.d0,toroidal_squared)),b(:,3))
  END SUBROUTINE complete_flux_direction

  ! Return B_R and B_Z in tesla. Use alpha for coordinates in metres,
  ! or alpha/L0**2 for gradients and radii in solver length units.
  PURE ELEMENTAL SUBROUTINE poloidal_field_from_gradient(dflux_dr,dflux_dz,radius,flux_scale,field_r,field_z)
    REAL*8, INTENT(IN) :: dflux_dr,dflux_dz,radius,flux_scale
    REAL*8, INTENT(OUT) :: field_r,field_z

    field_r = -flux_scale*dflux_dz/radius
    field_z =  flux_scale*dflux_dr/radius
  END SUBROUTINE

  ! Replace only the normal component (tesla) using the common flux trace.
  PURE FUNCTION impose_face_flux(poloidal,tangent,arc_derivative,dflux_dt,radius,flux_scale) RESULT(field)
    REAL*8, INTENT(IN) :: poloidal(2),tangent(2),arc_derivative,dflux_dt,radius,flux_scale
    REAL*8 :: field(2),normal(2),normal_field

    normal = [tangent(2),-tangent(1)]/arc_derivative
    normal_field = -flux_scale*dflux_dt/(radius*arc_derivative)
    field = poloidal + (normal_field-DOT_PRODUCT(poloidal,normal))*normal
  END FUNCTION

  ! Rotate the element flux gradient into the poloidal field at volume Gauss points.
  ! Coordinates and derivatives use solver length units; flux_scale is alpha / L0**2.
  SUBROUTINE apply_volume_flux_direction(b,bmod,radius,dshape_dr,dshape_dz,flux,flux_scale)
    REAL*8, INTENT(INOUT) :: b(:,:)
    REAL*8, INTENT(IN) :: bmod(:),radius(:),dshape_dr(:,:),dshape_dz(:,:),flux(:),flux_scale
    REAL*8 :: relative_flux(SIZE(flux))

    relative_flux = flux-flux(1)
    CALL poloidal_field_from_gradient(MATMUL(relative_flux,dshape_dr),MATMUL(relative_flux,dshape_dz), &
         radius,flux_scale,b(:,1),b(:,2))
    b(:,1) = b(:,1)/bmod
    b(:,2) = b(:,2)/bmod
    CALL complete_flux_direction(b)
  END SUBROUTINE apply_volume_flux_direction

  ! Only the tangential derivative of the shared flux trace is single-valued.
  ! It fixes B.normal for either orientation of the same curved face.
  SUBROUTINE apply_face_flux_direction(b,bmod,radius,dx_dt,dshape,flux,flux_scale)
    REAL*8, INTENT(INOUT) :: b(:,:)
    REAL*8, INTENT(IN) :: bmod(:),radius(:),dx_dt(:,:),dshape(:,:),flux(:),flux_scale
    REAL*8 :: ds,dpsi_dt(SIZE(b,1))
    INTEGER :: g

    dpsi_dt = MATMUL(dshape,flux-flux(1))
    DO g=1,SIZE(b,1)
       ds = NORM2(dx_dt(g,:))
       b(g,1:2) = impose_face_flux(bmod(g)*b(g,1:2),dx_dt(g,:),ds,dpsi_dt(g),radius(g),flux_scale)/bmod(g)
    ENDDO
    CALL complete_flux_direction(b)
  END SUBROUTINE apply_face_flux_direction

  SUBROUTINE cocos_coefficients(cocos, alpha_b, alpha_j, handedness, ierr)
    INTEGER, INTENT(IN) :: cocos
    REAL*8, INTENT(OUT) :: alpha_b, alpha_j
    INTEGER, INTENT(OUT) :: handedness, ierr
    INTEGER :: index
    REAL*8 :: scale

    alpha_b = 0.d0
    alpha_j = 0.d0
    handedness = 0
    ierr = -1
    index = cocos
    scale = 1.d0
    IF (cocos >= 11 .AND. cocos <= 18) THEN
       index = cocos-10
       scale = 1.d0/(2.d0*PI)
    ENDIF
    IF (index < 1 .OR. index > 8) RETURN
    ! Sauter & Medvedev (2013), Table I and Eqs. 19, 25, 27, 30:
    ! alpha_B = -sigma_RphiZ*sigma_Bp/(2*pi)**e_Bp; alpha_J = sigma_RphiZ*alpha_B.
    SELECT CASE (MOD(index-1, 4))
    CASE (0)
       alpha_b = -scale
       handedness = 1
    CASE (1)
       alpha_b = scale
       handedness = -1
    CASE (2)
       alpha_b = scale
       handedness = 1
    CASE (3)
       alpha_b = -scale
       handedness = -1
    END SELECT
    alpha_j = handedness*alpha_b
    ierr = 0
  END SUBROUTINE cocos_coefficients

  SUBROUTINE resolve_flux_coefficients(field_fit, current_fit, need_current, &
       cocos, alpha_b, alpha_j, metadata_conflict, ierr)
    TYPE(poloidal_field_fit_t), INTENT(INOUT) :: field_fit
    TYPE(toroidal_current_comparison_t), INTENT(IN) :: current_fit
    LOGICAL, INTENT(IN) :: need_current
    INTEGER, ALLOCATABLE, INTENT(IN) :: cocos
    REAL*8, INTENT(OUT) :: alpha_b, alpha_j
    LOGICAL, INTENT(OUT) :: metadata_conflict
    INTEGER, INTENT(OUT) :: ierr
    REAL*8 :: cocos_b, cocos_j
    INTEGER :: handedness

    alpha_b = 0.d0
    alpha_j = 0.d0
    metadata_conflict = .FALSE.
    ierr = -1
    IF (ALLOCATED(cocos)) THEN
       CALL cocos_coefficients(cocos, cocos_b, cocos_j, handedness, ierr)
       IF (ierr /= 0) RETURN
    ENDIF
    ierr = -1
    IF (field_fit%is_valid) THEN
       alpha_b = field_fit%applied_alpha
    ELSEIF (ALLOCATED(cocos)) THEN
       alpha_b = cocos_b
       IF (current_fit%is_valid) alpha_b = handedness*current_fit%applied_alpha
    ELSE
       RETURN
    ENDIF
    ierr = -1
    IF (current_fit%is_valid) THEN
       alpha_j = current_fit%applied_alpha
    ELSEIF (ALLOCATED(cocos)) THEN
       alpha_j = handedness*alpha_b
    ELSEIF (need_current) THEN
       RETURN
    ENDIF
    IF (ALLOCATED(cocos)) THEN
       metadata_conflict = ABS(alpha_b-cocos_b) > coefficient_tolerance*ABS(cocos_b)
       IF (need_current) metadata_conflict = metadata_conflict .OR. &
            ABS(alpha_j-cocos_j) > coefficient_tolerance*ABS(cocos_j)
    ENDIF
    IF (.NOT. field_fit%is_valid) THEN
       field_fit%applied_alpha = alpha_b
       field_fit%convention_id = MINLOC(ABS(canonical_flux_coefficients-alpha_b), DIM=1)
    ENDIF
    ierr = 0
  END SUBROUTINE resolve_flux_coefficients

  PURE FUNCTION weighted_current_square(weight, current) RESULT(term)
    REAL*8, INTENT(IN) :: weight, current
    REAL*8 :: term, mantissa
    INTEGER :: power

    ! Stored current tails can be smaller than 1e-200. Separate the powers
    ! of two so neither squaring nor weighting underflows before the sum.
    mantissa = FRACTION(weight)*FRACTION(current)**2
    power = EXPONENT(weight) + 2*EXPONENT(current)
    term = 0.d0
    IF (power + EXPONENT(mantissa) >= MINEXPONENT(term)) term = SCALE(mantissa, power)
  END FUNCTION weighted_current_square

  SUBROUTINE fit_toroidal_current_scale(unit_norm_squared, stored_norm_squared, &
       cross_product, reference_alpha, fit)
    REAL*8, INTENT(IN) :: unit_norm_squared, stored_norm_squared, cross_product, reference_alpha
    TYPE(toroidal_current_comparison_t), INTENT(OUT) :: fit
    REAL*8 :: alpha, applied, residual
    INTEGER :: convention

    ! Keep the legacy comparison diagnostics relative to alpha_B * unit current.
    CALL fit_toroidal_current_sign(reference_alpha**2*unit_norm_squared, &
         stored_norm_squared, reference_alpha*cross_product, fit)
    IF (.NOT. fit%is_valid) RETURN
    alpha = cross_product/unit_norm_squared
    convention = MINLOC(ABS(canonical_flux_coefficients-alpha), DIM=1)
    applied = canonical_flux_coefficients(convention)
    fit%alpha = alpha
    fit%applied_alpha = applied
    fit%applied_sign = INT(SIGN(1.d0, applied/reference_alpha))
    residual = MAX(applied**2*unit_norm_squared+stored_norm_squared-2.d0*applied*cross_product, 0.d0)
    fit%core_relative_l2 = SQRT(residual/stored_norm_squared)
  END SUBROUTINE fit_toroidal_current_scale

  SUBROUTINE reset_magnetic_geometry_state()
    CALL magnetic_equilibrium%clear()
    CALL magnetic_geometry_cache%clear()
    poloidal_field_fit = poloidal_field_fit_t()
    toroidal_current_comparison = toroidal_current_comparison_t()
    toroidal_current_from_flux = .FALSE.
  END SUBROUTINE reset_magnetic_geometry_state

  SUBROUTINE fit_poloidal_field_scale(geometry, br, bz, length_scale, fit, inside)
    TYPE(equilibrium_geometry_t), INTENT(IN) :: geometry
    REAL*8, INTENT(IN) :: br(:,:), bz(:,:), length_scale
    TYPE(poloidal_field_fit_t), INTENT(OUT) :: fit
    LOGICAL, OPTIONAL, INTENT(IN) :: inside(:,:)

    CALL compute_poloidal_fit(geometry, br, bz, length_scale, fit, inside)
    IF (PRESENT(inside) .AND. fit%sample_count < min_fit_samples) THEN
       CALL compute_poloidal_fit(geometry, br, bz, length_scale, fit)
       fit%full_grid_fallback = .TRUE.
    ENDIF
  END SUBROUTINE fit_poloidal_field_scale

  SUBROUTINE compute_poloidal_fit(geometry, br, bz, length_scale, fit, inside)
    TYPE(equilibrium_geometry_t), INTENT(IN) :: geometry
    LOGICAL, OPTIONAL, INTENT(IN) :: inside(:,:)
    REAL*8, INTENT(IN) :: br(:, :), bz(:, :)
    REAL*8, INTENT(IN) :: length_scale
    TYPE(poloidal_field_fit_t), INTENT(OUT) :: fit
    INTEGER :: ir, iz, candidate_index
    REAL*8 :: gr, gz, gnorm, bnorm
    REAL*8 :: max_gnorm, max_bnorm, numerator, denominator
    REAL*8 :: residual, reference_norm, r_safe, length_scale_squared
    REAL*8 :: applied_residual

    fit = poloidal_field_fit_t()
    IF (.NOT. geometry%is_initialized) RETURN
    IF (SIZE(br, 1) /= geometry%nz .OR. SIZE(br, 2) /= geometry%nr) RETURN
    IF (ANY(SHAPE(br) /= SHAPE(bz)) .OR. length_scale <= 0.d0) RETURN

    IF (PRESENT(inside)) THEN
       IF (ANY(SHAPE(inside) /= SHAPE(br))) ERROR STOP 'Invalid field fit mask dimensions'
    ENDIF

    ! The reference samples are at the knots of the bicubic interpolant.
    ! Use its stored derivatives for both the mesh and whole-grid fits.
    length_scale_squared = length_scale*length_scale
    max_gnorm = 0.d0
    max_bnorm = 0.d0
    DO ir = 1, geometry%nr
       r_safe = MAX(ABS(geometry%r(ir)), 1.d-12)
       DO iz = 1, geometry%nz
          IF (PRESENT(inside)) THEN
             IF (.NOT. inside(iz,ir)) CYCLE
          ENDIF
          gr = -geometry%psi_z(iz,ir)/(r_safe*length_scale_squared)
          gz = geometry%psi_r(iz,ir)/(r_safe*length_scale_squared)
          gnorm = HYPOT(gr, gz)
          bnorm = HYPOT(br(iz, ir), bz(iz, ir))
          IF (ieee_is_finite(gnorm)) max_gnorm = MAX(max_gnorm, gnorm)
          IF (ieee_is_finite(bnorm)) max_bnorm = MAX(max_bnorm, bnorm)
       ENDDO
    ENDDO
    IF (max_gnorm <= TINY(1.d0) .OR. max_bnorm <= TINY(1.d0)) RETURN

    numerator = 0.d0
    denominator = 0.d0
    reference_norm = 0.d0
    DO ir = 1, geometry%nr
       r_safe = MAX(ABS(geometry%r(ir)), 1.d-12)
       DO iz = 1, geometry%nz
          IF (PRESENT(inside)) THEN
             IF (.NOT. inside(iz,ir)) CYCLE
          ENDIF
          gr = -geometry%psi_z(iz,ir)/(r_safe*length_scale_squared)
          gz = geometry%psi_r(iz,ir)/(r_safe*length_scale_squared)
          gnorm = HYPOT(gr, gz)
          bnorm = HYPOT(br(iz, ir), bz(iz, ir))
          IF (.NOT. ieee_is_finite(gnorm) .OR. .NOT. ieee_is_finite(bnorm)) CYCLE
          IF (gnorm < near_null_fraction*max_gnorm .OR. &
               bnorm < near_null_fraction*max_bnorm) CYCLE
          numerator = numerator + gr*br(iz, ir) + gz*bz(iz, ir)
          denominator = denominator + gr*gr + gz*gz
          reference_norm = reference_norm + br(iz, ir)**2 + bz(iz, ir)**2
          fit%sample_count = fit%sample_count + 1
       ENDDO
    ENDDO
    IF (fit%sample_count < min_fit_samples .OR. denominator <= TINY(1.d0) .OR. &
         reference_norm <= TINY(1.d0)) RETURN

    fit%alpha = numerator/denominator
    residual = MAX(reference_norm - 2.d0*fit%alpha*numerator + &
         fit%alpha*fit%alpha*denominator, 0.d0)
    fit%relative_rms = SQRT(residual/reference_norm)
    candidate_index = MINLOC(ABS(canonical_flux_coefficients - fit%alpha), DIM=1)
    fit%convention_id = candidate_index
    fit%applied_alpha = canonical_flux_coefficients(candidate_index)
    fit%canonical_relative_difference = ABS(fit%alpha - fit%applied_alpha)/ &
         ABS(fit%applied_alpha)
    applied_residual = MAX(reference_norm - 2.d0*fit%applied_alpha*numerator + &
         fit%applied_alpha*fit%applied_alpha*denominator, 0.d0)
    fit%applied_relative_rms = SQRT(applied_residual/reference_norm)
    fit%is_valid = ieee_is_finite(fit%alpha) .AND. &
         ieee_is_finite(fit%relative_rms) .AND. &
         ieee_is_finite(fit%applied_relative_rms) .AND. &
         ieee_is_finite(fit%canonical_relative_difference)
  END SUBROUTINE compute_poloidal_fit


  SUBROUTINE fit_toroidal_current_sign(derived_norm_squared, &
       stored_norm_squared, cross_product, fit)
    REAL*8, INTENT(IN) :: derived_norm_squared, stored_norm_squared
    REAL*8, INTENT(IN) :: cross_product
    TYPE(toroidal_current_comparison_t), INTENT(OUT) :: fit
    REAL*8 :: applied_cross_product, raw_residual, applied_residual

    fit = toroidal_current_comparison_t()
    IF (.NOT. ieee_is_finite(derived_norm_squared) .OR. &
         .NOT. ieee_is_finite(stored_norm_squared) .OR. &
         .NOT. ieee_is_finite(cross_product)) RETURN
    IF (derived_norm_squared <= TINY(1.d0) .OR. &
         stored_norm_squared <= TINY(1.d0)) RETURN

    IF (cross_product < 0.d0) fit%applied_sign = -1
    applied_cross_product = REAL(fit%applied_sign, 8)*cross_product
    raw_residual = MAX(derived_norm_squared + stored_norm_squared - &
         2.d0*cross_product, 0.d0)
    applied_residual = MAX(derived_norm_squared + stored_norm_squared - &
         2.d0*applied_cross_product, 0.d0)

    fit%is_valid = .TRUE.
    fit%core_raw_relative_l2 = SQRT(raw_residual/stored_norm_squared)
    fit%core_relative_l2 = SQRT(applied_residual/stored_norm_squared)
    fit%core_norm_ratio = SQRT(derived_norm_squared/stored_norm_squared)
    fit%core_best_scale = applied_cross_product/derived_norm_squared
  END SUBROUTINE fit_toroidal_current_sign

  SUBROUTINE evaluate_flux_derived_toroidal_current(geometry, r, z, &
       length_scale, alpha, jtor, is_valid)
    TYPE(equilibrium_geometry_t), INTENT(IN) :: geometry
    REAL*8, INTENT(IN) :: r, z, length_scale, alpha
    REAL*8, INTENT(OUT) :: jtor
    LOGICAL, INTENT(OUT) :: is_valid
    REAL*8 :: psi, psi_r, psi_z, psi_rr, psi_zz, psi_rz
    REAL*8 :: grad_shafranov_psi

    jtor = 0.d0
    is_valid = .FALSE.
    IF (.NOT. geometry%is_initialized .OR. length_scale <= 0.d0) RETURN
    IF (ABS(r) <= 1.d-12) RETURN

    CALL geometry%evaluate_flux(r, z, psi, psi_r, psi_z, psi_rr, psi_zz, psi_rz)
    grad_shafranov_psi = psi_rr - psi_r/r + psi_zz
    jtor = -alpha*grad_shafranov_psi/ &
         (vacuum_permeability*r*length_scale**3)
    is_valid = ieee_is_finite(jtor)
  END SUBROUTINE evaluate_flux_derived_toroidal_current

  SUBROUTINE magnetic_geometry_cache_build(this, geometry, node_coordinates, &
       elements, volume_shape, face_nodes, face_shape)
    CLASS(magnetic_geometry_cache_t), INTENT(INOUT) :: this
    TYPE(equilibrium_geometry_t), INTENT(IN) :: geometry
    REAL*8, INTENT(IN) :: node_coordinates(:, :)
    INTEGER, INTENT(IN) :: elements(:, :), face_nodes(:, :)
    REAL*8, INTENT(IN) :: volume_shape(:, :), face_shape(:, :)
    INTEGER :: inode, ielem, iface, igauss
    REAL*8 :: xy(2)
    REAL*8, ALLOCATABLE :: element_coordinates(:, :), face_coordinates(:, :)

    CALL this%clear()
    IF (.NOT. geometry%is_initialized) RETURN
    IF (SIZE(node_coordinates, 2) < 2) RETURN

    ALLOCATE(this%nodal_psi_normalized(SIZE(node_coordinates, 1)))
    ALLOCATE(this%nodal_rho(SIZE(node_coordinates, 1)))
    ALLOCATE(this%nodal_normal(SIZE(node_coordinates, 1), 2))
    ALLOCATE(this%nodal_region(SIZE(node_coordinates, 1)))
    DO inode = 1, SIZE(node_coordinates, 1)
       CALL geometry%evaluate_topology(node_coordinates(inode, 1), &
            node_coordinates(inode, 2), this%nodal_psi_normalized(inode), &
            this%nodal_rho(inode), this%nodal_normal(inode, :), &
            this%nodal_region(inode))
    ENDDO

    ALLOCATE(this%volume_psi_normalized(SIZE(volume_shape, 1), SIZE(elements, 1)))
    ALLOCATE(this%volume_rho(SIZE(volume_shape, 1), SIZE(elements, 1)))
    ALLOCATE(this%volume_normal(SIZE(volume_shape, 1), SIZE(elements, 1), 2))
    ALLOCATE(this%volume_region(SIZE(volume_shape, 1), SIZE(elements, 1)))
    ALLOCATE(element_coordinates(SIZE(elements, 2), 2))
    DO ielem = 1, SIZE(elements, 1)
       element_coordinates = node_coordinates(elements(ielem, :), 1:2)
       DO igauss = 1, SIZE(volume_shape, 1)
          xy = MATMUL(volume_shape(igauss, :), element_coordinates)
          CALL geometry%evaluate_topology(xy(1), xy(2), &
               this%volume_psi_normalized(igauss, ielem), &
               this%volume_rho(igauss, ielem), &
               this%volume_normal(igauss, ielem, :), &
               this%volume_region(igauss, ielem))
       ENDDO
    ENDDO
    DEALLOCATE(element_coordinates)

    ALLOCATE(this%face_psi_normalized(SIZE(face_shape, 1), &
         SIZE(face_nodes, 1), SIZE(elements, 1)))
    ALLOCATE(this%face_rho(SIZE(face_shape, 1), SIZE(face_nodes, 1), &
         SIZE(elements, 1)))
    ALLOCATE(this%face_normal(SIZE(face_shape, 1), SIZE(face_nodes, 1), &
         SIZE(elements, 1), 2))
    ALLOCATE(this%face_region(SIZE(face_shape, 1), SIZE(face_nodes, 1), &
         SIZE(elements, 1)))
    ALLOCATE(face_coordinates(SIZE(face_nodes, 2), 2))
    DO ielem = 1, SIZE(elements, 1)
       DO iface = 1, SIZE(face_nodes, 1)
          face_coordinates = node_coordinates(&
               elements(ielem, face_nodes(iface, :)), 1:2)
          DO igauss = 1, SIZE(face_shape, 1)
             xy = MATMUL(face_shape(igauss, :), face_coordinates)
             CALL geometry%evaluate_topology(xy(1), xy(2), &
                  this%face_psi_normalized(igauss, iface, ielem), &
                  this%face_rho(igauss, iface, ielem), &
                  this%face_normal(igauss, iface, ielem, :), &
                  this%face_region(igauss, iface, ielem))
          ENDDO
       ENDDO
    ENDDO
    DEALLOCATE(face_coordinates)

    this%generation = this%generation + 1
    this%equilibrium_generation = geometry%generation
    this%is_initialized = .TRUE.
  END SUBROUTINE magnetic_geometry_cache_build

  SUBROUTINE magnetic_geometry_cache_clear(this)
    CLASS(magnetic_geometry_cache_t), INTENT(INOUT) :: this

    IF (ALLOCATED(this%nodal_psi_normalized)) DEALLOCATE(this%nodal_psi_normalized)
    IF (ALLOCATED(this%nodal_rho)) DEALLOCATE(this%nodal_rho)
    IF (ALLOCATED(this%nodal_normal)) DEALLOCATE(this%nodal_normal)
    IF (ALLOCATED(this%nodal_region)) DEALLOCATE(this%nodal_region)
    IF (ALLOCATED(this%volume_psi_normalized)) DEALLOCATE(this%volume_psi_normalized)
    IF (ALLOCATED(this%volume_rho)) DEALLOCATE(this%volume_rho)
    IF (ALLOCATED(this%volume_normal)) DEALLOCATE(this%volume_normal)
    IF (ALLOCATED(this%volume_region)) DEALLOCATE(this%volume_region)
    IF (ALLOCATED(this%face_psi_normalized)) DEALLOCATE(this%face_psi_normalized)
    IF (ALLOCATED(this%face_rho)) DEALLOCATE(this%face_rho)
    IF (ALLOCATED(this%face_normal)) DEALLOCATE(this%face_normal)
    IF (ALLOCATED(this%face_region)) DEALLOCATE(this%face_region)
    this%is_initialized = .FALSE.
    this%equilibrium_generation = 0
  END SUBROUTINE magnetic_geometry_cache_clear

  SUBROUTINE set_restart_geometry_reference(psi_lcfs, r_axis, z_axis, a_minor)
    REAL*8, INTENT(IN) :: psi_lcfs, r_axis, z_axis, a_minor

    restart_reference_is_present = .TRUE.
    restart_psi_lcfs = psi_lcfs
    restart_r_axis = r_axis
    restart_z_axis = z_axis
    restart_a_minor = a_minor
  END SUBROUTINE set_restart_geometry_reference

  SUBROUTINE compare_restart_geometry(length_scale, mismatch, message)
    REAL*8, INTENT(IN) :: length_scale
    LOGICAL, INTENT(OUT) :: mismatch
    CHARACTER(LEN=*), INTENT(OUT) :: message
    REAL*8 :: psi_error, axis_error, a_error, current_r, current_z, current_a

    mismatch = .FALSE.
    message = ''
    IF (.NOT. restart_reference_is_present) RETURN
    restart_reference_is_present = .FALSE.

    current_r = magnetic_equilibrium%r_axis*length_scale
    current_z = magnetic_equilibrium%z_axis*length_scale
    current_a = magnetic_equilibrium%a_minor*length_scale
    psi_error = ABS(magnetic_equilibrium%psi_lcfs - restart_psi_lcfs)/ &
         MAX(1.d0, ABS(magnetic_equilibrium%psi_lcfs), ABS(restart_psi_lcfs))
    axis_error = HYPOT(current_r - restart_r_axis, current_z - restart_z_axis)/ &
         MAX(1.d0, ABS(current_r), ABS(current_z), ABS(restart_r_axis), &
         ABS(restart_z_axis))
    a_error = ABS(current_a - restart_a_minor)/ &
         MAX(1.d0, ABS(current_a), ABS(restart_a_minor))
    mismatch = MAX(psi_error, axis_error, a_error) > restart_comparison_tolerance
    IF (mismatch) THEN
       WRITE(message, '(A,3(1X,ES10.3))') &
            'Restart magnetic geometry differs (psi, axis, a):', &
            psi_error, axis_error, a_error
    ENDIF
  END SUBROUTINE compare_restart_geometry

END MODULE magnetic_geometry_state

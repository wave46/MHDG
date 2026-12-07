! Compare reconstructed poloidal fields with the dimensional equilibrium at HDG quadrature points.
MODULE adaptivity_field
  USE ieee_arithmetic, ONLY: ieee_is_finite
  USE globals, ONLY: refElPol, simpar, phys
  USE magnetic_geometry_state, ONLY: equilibrium => magnetic_equilibrium, poloidal_field_fit
  USE magnetic_geometry_state, ONLY: poloidal_field_from_gradient, impose_face_flux
  USE interpolation, ONLY: eval_bicubic_value
  IMPLICIT NONE
  PRIVATE
  PUBLIC :: retain_repair_field, clear_repair_field, candidate_field_error, repair_field_available

  REAL*8, ALLOCATABLE, SAVE :: toroidal_grid(:,:), toroidal_r(:,:), toroidal_z(:,:), toroidal_rz(:,:)

  TYPE field_comparison
     REAL*8 :: max_difference = 0, max_reference = 0, max_total = 0
     LOGICAL :: physically_possible = .TRUE.
   CONTAINS
     PROCEDURE :: sample => compare_at_point
  END TYPE
CONTAINS
  FUNCTION candidate_field_error(xy,possible) RESULT(error)
    REAL*8, INTENT(IN) :: xy(:,:) ! Fekete nodes by (R,Z), in metres
    LOGICAL, INTENT(OUT) :: possible
    REAL*8 :: error, coordinates(SIZE(xy,1),2), flux(SIZE(xy,1))
    REAL*8 :: magnitude(SIZE(xy,1)), unit_poloidal(SIZE(xy,1),2)
    TYPE(field_comparison) :: comparison
    LOGICAL :: valid

    ! A negative error denotes an invalid field or mapping.
    error = -1
    possible = .TRUE.
    IF (.NOT.ALL(ieee_is_finite(xy)) .OR. MINVAL(xy(:,1)) <= 0) RETURN
    CALL sample_nodal_field(xy,flux,magnitude,unit_poloidal,valid)
    IF (.NOT.valid) RETURN
    ! Differentiate offsets to preserve significant digits on thin triangles.
    coordinates = xy - SPREAD(xy(1,:),1,SIZE(xy,1))
    flux = flux - flux(1)
    CALL check_volume_points(comparison,xy(1,:),coordinates,flux,magnitude,valid)
    IF (valid) CALL check_face_points(comparison,xy(1,:),coordinates,flux,magnitude,unit_poloidal,valid)
    possible = comparison%physically_possible
    IF (valid) error = comparison%max_difference / &
         (comparison%max_reference + 64*EPSILON(error)*comparison%max_total)
  END FUNCTION

  SUBROUTINE sample_nodal_field(xy,flux,magnitude,unit_poloidal,valid)
    REAL*8, INTENT(IN) :: xy(:,:)
    REAL*8, INTENT(OUT) :: flux(:), magnitude(:), unit_poloidal(:,:)
    LOGICAL, INTENT(OUT) :: valid
    REAL*8 :: poloidal(2), toroidal
    INTEGER :: node
    valid = .FALSE.
    DO node = 1,SIZE(xy,1)
       CALL background_field(xy(node,:),flux(node),poloidal)
       CALL eval_bicubic_value(equilibrium%nz,equilibrium%z,equilibrium%nr,equilibrium%r, &
            toroidal_grid,toroidal_r,toroidal_z,toroidal_rz,xy(node,2)/phys%lscale,xy(node,1)/phys%lscale,toroidal)
       magnitude(node) = NORM2([poloidal,toroidal])
       IF (.NOT.ieee_is_finite(magnitude(node)) .OR. magnitude(node) <= 0) RETURN
       unit_poloidal(node,:) = poloidal/magnitude(node)
    ENDDO
    valid = .TRUE.
  END SUBROUTINE

  SUBROUTINE check_volume_points(comparison,origin,coordinates,flux,magnitude,valid)
    TYPE(field_comparison), INTENT(INOUT) :: comparison
    REAL*8, INTENT(IN) :: origin(2), coordinates(:,:), flux(:), magnitude(:)
    LOGICAL, INTENT(OUT) :: valid
    REAL*8 :: point(2), tangent_xi(2), tangent_eta(2), jacobian, flux_xi, flux_eta, poloidal(2), total
    REAL*8 :: flux_r, flux_z
    INTEGER :: gauss
    valid = .FALSE.
    DO gauss = 1,SIZE(refElPol%N2D,1)
       point = origin + MATMUL(refElPol%N2D(gauss,:),coordinates)
       tangent_xi = MATMUL(refElPol%Nxi2D(gauss,:),coordinates)
       tangent_eta = MATMUL(refElPol%Neta2D(gauss,:),coordinates)
       jacobian = tangent_xi(1)*tangent_eta(2) - tangent_xi(2)*tangent_eta(1)
       IF (.NOT.ieee_is_finite(jacobian) .OR. jacobian <= 0 .OR. point(1) <= 0) RETURN
       flux_xi = DOT_PRODUCT(refElPol%Nxi2D(gauss,:),flux)
       flux_eta = DOT_PRODUCT(refElPol%Neta2D(gauss,:),flux)
       flux_r = (tangent_eta(2)*flux_xi - tangent_xi(2)*flux_eta)/jacobian
       flux_z = (tangent_xi(1)*flux_eta - tangent_eta(1)*flux_xi)/jacobian
       CALL poloidal_field_from_gradient(flux_r,flux_z,point(1),poloidal_field_fit%applied_alpha,poloidal(1),poloidal(2))
       total = DOT_PRODUCT(refElPol%N2D(gauss,:),magnitude)
       IF (.NOT.comparison%sample(point,poloidal,total)) RETURN
    ENDDO
    valid = .TRUE.
  END SUBROUTINE

  SUBROUTINE check_face_points(comparison,origin,coordinates,flux,magnitude,unit_poloidal,valid)
    TYPE(field_comparison), INTENT(INOUT) :: comparison
    REAL*8, INTENT(IN) :: origin(2), coordinates(:,:), flux(:), magnitude(:), unit_poloidal(:,:)
    LOGICAL, INTENT(OUT) :: valid
    REAL*8 :: point(2), tangent(2), length, flux_derivative, total, poloidal(2)
    INTEGER :: gauss, face, nodes(refElPol%Nfacenodes)
    valid = .FALSE.
    DO face = 1,refElPol%Nfaces
       nodes = refElPol%face_nodes(face,:)
       DO gauss = 1,SIZE(refElPol%N1D,1)
          point = origin + MATMUL(refElPol%N1D(gauss,:),coordinates(nodes,:))
          tangent = MATMUL(refElPol%Nxi1D(gauss,:),coordinates(nodes,:))
          length = NORM2(tangent)
          IF (length <= 0 .OR. point(1) <= 0) RETURN
          flux_derivative = DOT_PRODUCT(refElPol%Nxi1D(gauss,:),flux(nodes)-flux(nodes(1)))
          total = DOT_PRODUCT(refElPol%N1D(gauss,:),magnitude(nodes))
          poloidal = total*MATMUL(refElPol%N1D(gauss,:),unit_poloidal(nodes,:))
          poloidal = impose_face_flux(poloidal,tangent,length,flux_derivative,point(1),poloidal_field_fit%applied_alpha)
          IF (.NOT.comparison%sample(point,poloidal,total)) RETURN
       ENDDO
    ENDDO
    valid = .TRUE.
  END SUBROUTINE

  LOGICAL FUNCTION compare_at_point(this,point,poloidal,total) RESULT(valid)
    CLASS(field_comparison), INTENT(INOUT) :: this
    REAL*8, INTENT(IN) :: point(2), poloidal(2), total
    REAL*8 :: flux, reference(2)
    valid = .FALSE.
    IF (.NOT.ALL(ieee_is_finite(poloidal)) .OR. .NOT.ieee_is_finite(total) .OR. total <= 0) RETURN
    IF (DOT_PRODUCT(poloidal,poloidal) > (1+64*EPSILON(total))*total**2) this%physically_possible = .FALSE.
    CALL background_field(point,flux,reference)
    IF (.NOT.ALL(ieee_is_finite(reference))) RETURN
    this%max_difference = MAX(this%max_difference,NORM2(poloidal-reference))
    this%max_reference = MAX(this%max_reference,NORM2(reference))
    this%max_total = MAX(this%max_total,total)
    valid = .TRUE.
  END FUNCTION

  SUBROUTINE background_field(point,flux,poloidal)
    REAL*8, INTENT(IN) :: point(2)
    REAL*8, INTENT(OUT) :: flux, poloidal(2)
    REAL*8 :: flux_r, flux_z, radius
    radius = point(1)/phys%lscale
    CALL equilibrium%evaluate_flux(radius,point(2)/phys%lscale,flux,flux_r,flux_z)
    poloidal = poloidal_field_fit%applied_alpha*[-flux_z,flux_r]/(MAX(ABS(radius),1.d-12)*simpar%refval_length**2)
  END SUBROUTINE

  SUBROUTINE retain_repair_field(b,dr,dz,drz)
    REAL*8, ALLOCATABLE, INTENT(INOUT) :: b(:,:), dr(:,:), dz(:,:), drz(:,:)
    CALL MOVE_ALLOC(b,toroidal_grid)
    CALL MOVE_ALLOC(dr,toroidal_r)
    CALL MOVE_ALLOC(dz,toroidal_z)
    CALL MOVE_ALLOC(drz,toroidal_rz)
  END SUBROUTINE

  LOGICAL FUNCTION repair_field_available()
    repair_field_available = ALLOCATED(toroidal_grid) .AND. equilibrium%is_initialized
  END FUNCTION

  SUBROUTINE clear_repair_field()
    IF (ALLOCATED(toroidal_grid)) DEALLOCATE(toroidal_grid,toroidal_r,toroidal_z,toroidal_rz)
  END SUBROUTINE
END MODULE

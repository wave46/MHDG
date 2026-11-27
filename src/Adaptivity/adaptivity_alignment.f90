MODULE adaptivity_alignment_module
  USE globals, ONLY: phys, refElPol, pv_sound_speed
  USE physics, ONLY: cons2phys, cons2phys_gradients
  USE reference_element, ONLY: cell_area_weights
  IMPLICIT NONE
  PRIVATE
  PUBLIC :: relative_gradient_tensor, gradient_shape

CONTAINS

  ! One donor triangle. Each selected physical field contributes
  ! integral(grad f * grad f^T) / integral(f^2), packed as xx, xy, yy in m^-2.
  SUBROUTINE relative_gradient_tensor(x,u,q,fields,tensor)
    REAL*8, INTENT(IN) :: x(:,:), u(:), q(:)
    INTEGER, INTENT(IN) :: fields(:)
    REAL*8, INTENT(OUT) :: tensor(3)
    REAL*8 :: state(refElPol%NGauss2D,phys%neq), physical(refElPol%NGauss2D,phys%npv)
    REAL*8 :: q_gauss(refElPol%NGauss2D,2*phys%neq), gradient(2,phys%npv)
    REAL*8 :: weights(refElPol%NGauss2D), moment(3,SIZE(fields)), g(2), norm_squared
    INTEGER :: k, i, scale_field

    state = MATMUL(refElPol%N2D,TRANSPOSE(RESHAPE(u,[phys%neq,SIZE(x,1)])))
    q_gauss = MATMUL(refElPol%N2D,TRANSPOSE(RESHAPE(q,[2*phys%neq,SIZE(x,1)])))/phys%lscale
    CALL cons2phys(state,physical)
    weights = cell_area_weights(refElPol,x)

    moment = 0.d0
    DO k=1,SIZE(weights)
       CALL cons2phys_gradients(state(k,:),physical(k,:),RESHAPE(q_gauss(k,:),[2,phys%neq]),gradient)
       DO i=1,SIZE(fields)
          g = gradient(:,fields(i))
          moment(:,i) = moment(:,i)+weights(k)*[g(1)**2,g(1)*g(2),g(2)**2]
       END DO
    END DO

    tensor = 0.d0
    DO i=1,SIZE(fields)
       scale_field = fields(i)
       ! The Ti/Te parallel velocity is normalized by cell RMS sound speed.
#ifdef TEMPERATURE
       IF (scale_field==2) scale_field = pv_sound_speed
#endif
       norm_squared = DOT_PRODUCT(weights,physical(:,scale_field)**2)
       IF (norm_squared>0.d0) tensor = tensor+moment(:,i)/norm_squared
    END DO
  END SUBROUTINE relative_gradient_tensor

  ! The steep axis has shape eigenvalue one. Its inverse length is zero for a uniform field.
  PURE SUBROUTINE gradient_shape(tensor,cap,shape,inverse_length)
    REAL*8, INTENT(IN) :: tensor(3),cap
    REAL*8, INTENT(OUT) :: shape(3),inverse_length
    REAL*8 :: high,low,normal(2),ratio

    CALL principal_axes(tensor,high,low,normal)
    inverse_length = SQRT(MAX(0.d0,high))
    shape = [1.d0,0.d0,1.d0]
    IF (high<=0.d0) RETURN
    ratio = MAX(1.d0/cap**2,low/high)
    shape = ratio*shape+(1.d0-ratio)*[normal(1)**2,normal(1)*normal(2),normal(2)**2]
  END SUBROUTINE gradient_shape

  PURE SUBROUTINE principal_axes(a,high,low,axis)
    REAL*8, INTENT(IN) :: a(3)
    REAL*8, INTENT(OUT) :: high,low,axis(2)
    REAL*8 :: radius,angle
    radius = HYPOT(a(1)-a(3),2.d0*a(2))
    high = (a(1)+a(3)+radius)/2.d0
    low = (a(1)+a(3)-radius)/2.d0
    angle = 0.d0
    IF (radius>0.d0) angle = 0.5d0*ATAN2(2.d0*a(2),a(1)-a(3))
    axis = [COS(angle),SIN(angle)]
  END SUBROUTINE principal_axes

END MODULE adaptivity_alignment_module

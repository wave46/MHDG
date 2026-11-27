PROGRAM test_physical_gradients
  USE globals, ONLY: phys,switch,numer
  USE physics, ONLY: cons2phys,cons2phys_gradients
#ifdef TEMPERATURE
  USE physics, ONLY: set_model_layout
#else
  USE physics, ONLY: initPhys
#endif
  IMPLICIT NONE
  REAL*8, ALLOCATABLE :: state(:),q(:,:)
  INTEGER :: i

  phys%Mref = 7.d0
  phys%a = 3.d0
  switch%logrho = .FALSE.
  switch%thresh = 0
#ifdef TEMPERATURE
  CALL set_model_layout()
#else
  CALL initPhys()
#endif
  ALLOCATE(state(phys%neq),q(2,phys%neq))
  DO i=1,phys%neq
     state(i) = 1.d0+i
     q(:,i) = [0.2d0*i,(-0.5d0)**i]
  END DO
  CALL check_gradient()

#ifdef TEMPERATURE
  ! Negative optional densities exercise the ABS branches of cons2phys.
  state(5:) = -state(5:)
  state(3) = -1.d0
  CALL check_gradient()
  state(4) = -2.d0
  CALL check_gradient()
  ! Perturb only density inside its floor, keeping the other inputs fixed.
  state(1) = -1.d0
  q(:,2:) = 0.d0
  CALL check_gradient()
#else
  switch%logrho = .TRUE.
  CALL check_gradient()
  switch%thresh = 1
  numer%thr = 3.d0
  state(1) = 0.5d0
  state(3:) = -state(3:)
  CALL check_gradient()
#endif
  WRITE(*,*) 'Physical-variable gradients agree with cons2phys'

CONTAINS
  SUBROUTINE check_gradient()
    REAL*8, PARAMETER :: step = 1.d-5
    REAL*8 :: up(1,phys%npv),plus(1,phys%npv),minus(1,phys%npv)
    REAL*8 :: grad(2,phys%npv),numerical(phys%npv)
    INTEGER :: d,field

    CALL cons2phys(RESHAPE(state,[1,phys%neq]),up)
    CALL cons2phys_gradients(state,up(1,:),q,grad)
    DO d=1,SIZE(q,1)
       CALL cons2phys(RESHAPE(state+step*q(d,:),[1,phys%neq]),plus)
       CALL cons2phys(RESHAPE(state-step*q(d,:),[1,phys%neq]),minus)
       numerical = (plus(1,:)-minus(1,:))/(2.d0*step)
       DO field=1,phys%npv
          IF (ABS(grad(d,field)-numerical(field))<=1.d-8*MAX(1.d0,ABS(numerical(field)))) CYCLE
          WRITE(*,*) 'Field, direction, analytic and numerical gradient:',field,d,grad(d,field),numerical(field)
          ERROR STOP 'physical-variable gradient mismatch'
       END DO
    END DO
  END SUBROUTINE
END PROGRAM

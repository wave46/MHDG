PROGRAM test_stabilization_isothermal
  USE globals, ONLY: phys, switch, numer, Mesh, refElPol, stab_automatic
  USE physics, ONLY: cons2phys, computeTauGaussPoints, jacobianMatricesFace
  IMPLICIT NONE

  REAL*8 :: state(1,2), primitive(1,3), diffusion(2,2), b(3)

  phys%a = 1.44d0
  numer%stab = stab_automatic
  switch%axisym = .TRUE.
  switch%thresh = 0
  refElPol%ndeg = 3
  ALLOCATE(Mesh%elemSize(1))
  Mesh%elemSize = .6d0
  state(1,:) = [1.7d0,-.8d0]
  diffusion = 0.d0
  diffusion(1,1) = .15d0
  diffusion(2,2) = .04d0
  b = [.3d0,.4d0,SQRT(.75d0)]
  switch%logrho = .FALSE.
  CALL cons2phys(state,primitive)
  CALL check_face([.6d0,.8d0])
  CALL check_face([-.6d0,-.8d0,0.d0])
  CALL check_face([0.d0,0.d0,1.d0])
  CALL check_face([.8d0,-.6d0])
  switch%logrho = .TRUE.
  state(1,1) = LOG(state(1,1))
  CALL cons2phys(state,primitive)
  CALL check_face([.6d0,.8d0])
  WRITE(*,*) 'Isothermal stabilization values: PASS'

CONTAINS

  SUBROUTINE check_face(normal)
    REAL*8, INTENT(IN) :: normal(:)
    REAL*8 :: a(2,2), tau(2,2), derivative(2,2), expected(2,2)
    REAL*8 :: trace, determinant, spectral_radius
    INTEGER :: row

    ! Compute the spectral radius independently from the projected flux Jacobian.
    CALL jacobianMatricesFace(state(1,:),DOT_PRODUCT(b(1:SIZE(normal)),normal),a)
    trace = a(1,1) + a(2,2)
    determinant = a(1,1)*a(2,2) - a(1,2)*a(2,1)
    spectral_radius = 0.5d0*(ABS(trace) + SQRT(trace**2-4.d0*determinant))
    expected = 0.d0
    DO row=1,2
       expected(row,row) = spectral_radius + refElPol%ndeg/Mesh%elemSize(1)*diffusion(row,row)
    ENDDO
    CALL computeTauGaussPoints(primitive(1,:),state(1,:),b,normal,1,[2.1d0,-.3d0],tau,diffusion,derivative)
    IF (.NOT.(MAXVAL(ABS(tau-expected)) < 1.d-13)) ERROR STOP 'Unexpected isothermal face stabilization'
    IF (.NOT.ALL(derivative == 0.d0)) ERROR STOP 'Expected a frozen isothermal stabilization tangent'
  END SUBROUTINE check_face

END PROGRAM test_stabilization_isothermal

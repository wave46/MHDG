PROGRAM test_stabilization_values
  USE globals, ONLY: phys,simpar,switch,numer,Mesh,refElPol,refElTor,stab_automatic
  USE physics, ONLY: parallel_heat_conduction_flux
  USE physics, ONLY: set_model_layout,cons2phys,computeTauGaussPoints,jacobianMatricesFace,initialize_neutral_rate_runtime_constants
  USE flux_surface_geometry, ONLY: core_surface_geometry
  IMPLICIT NONE
#ifdef TOR3D
  INTEGER, PARAMETER :: ndim=3
#else
  INTEGER, PARAMETER :: ndim=2
#endif
  REAL*8 :: u(1,5),b(3),n(ndim),xy(2),diffusion(5,5)
  REAL*8 :: tau(5,5),expected(5,5),original(5,5)
  REAL*8, ALLOCATABLE :: up(:,:)
  REAL*8 :: advective,bn,length_factor,heat_length_factor,geometry
  INTEGER :: i,checks

  CALL set_model_layout()
  ALLOCATE(up(1,phys%npv))
  simpar%Ndim=ndim;simpar%Neq=5
  phys%lscale=1.901d-3
  phys%Mref=1.3d0;phys%diff_pari=.4d0;phys%diff_pare=.7d0
  phys%T_fluxlim_maxi=.6d0;phys%T_fluxlim_maxe=.9d0
  phys%c_fli=.2d0;phys%c_fle=.3d0
  switch%testcase=50;numer%stab=stab_automatic
  ALLOCATE(Mesh%elemSize(1));Mesh%elemSize=.7d0;refElPol%ndeg=3
  b=[.2d0,.4d0,SQRT(.8d0)];n=0.d0;n(1:2)=[.6d0,.8d0]
  xy=[2.1d0,-.3d0]
  length_factor=refElPol%ndeg/Mesh%elemSize(1)
  heat_length_factor=length_factor
  diffusion=0.d0
  DO i=1,5
    diffusion(i,i)=.1d0*i
  ENDDO
  checks=0
  CALL check_state([.8d0,-.15d0,1.6d0,2.2d0,.1d0])
  CALL check_state([1.d0,3.d0,6.5d0,.4d0,.2d0])
  CALL check_state([1.d-8,0.d0,2.d-8,1.d-8,3.d-9])
  CALL check_state([1.d0,0.d0,-1.d-6,1.d0,.1d0])
  n(1:2)=[-.6d0,-.8d0]
  CALL check_state([.8d0,-.15d0,1.6d0,2.2d0,.1d0])
  n(1:2)=[2.d0,-1.d0]/SQRT(5.d0)
  CALL check_state([.8d0,-.15d0,1.6d0,2.2d0,.1d0])
#ifdef TOR3D
  CALL check_toroidal_faces()
#endif
#ifndef TOR3D
  CALL check_core_tau('neoclassical')
  CALL check_core_tau('mean_free_path')
#endif
  WRITE(*,*) 'Stabilization values: PASS; dimension, checks:',ndim,checks

CONTAINS

#ifndef TOR3D
  SUBROUTINE check_core_tau(mode)
    CHARACTER(*), INTENT(IN) :: mode
    REAL*8 :: state(5),trial(1,5),physical(1,phys%npv),derivative(5,5)
    REAL*8 :: plus(5,5),minus(5,5),alpha,parallel,step,numeric(2)
    TYPE(parallel_heat_conduction_flux) :: heat_flux
    INTEGER :: row,j
    IF (.NOT.ALLOCATED(core_surface_geometry%rho)) &
         ALLOCATE(core_surface_geometry%rho(2),core_surface_geometry%L(2),core_surface_geometry%eps(2))
    core_surface_geometry%rho=[0.d0,1.d0]
    core_surface_geometry%L=25.d0;core_surface_geometry%eps=.2d0
    phys%epn=2.5d0;simpar%refval_temperature=1.d3;simpar%refval_density=1.d19
    phys%T_fluxlim_maxi=1.d3;phys%T_fluxlim_maxe=1.d3
    ! Requesting dtau also evaluates the existing neutral row.
    phys%a=1.d0;phys%diff_nn=100.d0;phys%diff_nn_min=1.d-4;phys%neutralp_ti_supp=.01d0
    simpar%refval_time=1.d-6
    CALL initialize_neutral_rate_runtime_constants()
    phys%alpha_iz=0.d0;phys%alpha_iz(1,1)=LOG(4.d5)
    phys%alpha_cx=0.d0;phys%alpha_cx(1)=LOG(5.d5)
    state=[1.2d0,.18d0,1.d0,1.5d0,.2d0];trial(1,:)=state
    n=[.6d0,.8d0]
    CALL cons2phys(trial,physical)
    CALL computeTauGaussPoints(physical(1,:),state,b,n,1,xy,original,diffusion)
    phys%core_heat_conduction_mode=mode
    CALL computeTauGaussPoints(physical(1,:),state,b,n,1,xy,tau,diffusion,derivative,1,.5d0)
    expected=original
    geometry=ABS(DOT_PRODUCT(b(1:ndim),n))*NORM2(b(1:ndim))*length_factor/state(1)
    CALL heat_flux%init(state,1,.5d0)
    CALL heat_flux%evaluate_conductivities()
    DO row=3,4
      parallel=phys%diff_pari
      IF (row==4) parallel=phys%diff_pare
      alpha=heat_flux%ion_heat_flux%conductivity%value
      IF (row==4) alpha=heat_flux%electron_heat_flux%conductivity%value
      expected(row,row)=original(row,row)+geometry*parallel* &
           ((2.d0/(3.d0*phys%Mref))**phys%epn*alpha-physical(1,row+4)**2.5d0)
    ENDDO
    CALL close(tau,expected)
    DO j=1,5
      step=1.d-6*MAX(ABS(state(j)),.1d0)
      trial(1,:)=state;trial(1,j)=state(j)+step;CALL cons2phys(trial,physical)
      CALL computeTauGaussPoints(physical(1,:),trial(1,:),b,n,1,xy,plus,diffusion,topology_region=1,rho=.5d0)
      trial(1,j)=state(j)-step;CALL cons2phys(trial,physical)
      CALL computeTauGaussPoints(physical(1,:),trial(1,:),b,n,1,xy,minus,diffusion,topology_region=1,rho=.5d0)
      numeric=[plus(3,3)-minus(3,3),plus(4,4)-minus(4,4)]/(2.d0*step)
      IF (ANY(ABS(numeric-derivative(3:4,j))>3.d-7*MAX(1.d0,ABS(numeric),ABS(derivative(3:4,j))))) &
           ERROR STOP 'core thermal tau derivative'
      checks=checks+1
    ENDDO
    phys%core_heat_conduction_mode='off'
  END SUBROUTINE check_core_tau
#endif

  SUBROUTINE check_state(state)
    REAL*8, INTENT(IN) :: state(5)
    u(1,:)=state
    CALL cons2phys(u,up)
    bn=DOT_PRODUCT(b(1:ndim),n)
    advective=ABS(bn)*MAX(5.d0/3.d0*ABS(state(2)/state(1)), &
         ABS(state(2)/state(1))+SQRT(ABS(10.d0/9.d0*(state(3)+state(4))/state(1) &
         -5.d0/9.d0*(state(2)/state(1))**2)))
    expected=0.d0
    DO i=1,5
      expected(i,i)=advective+diffusion(i,i)*length_factor
    ENDDO
    geometry=ABS(bn)*NORM2(b(1:ndim))*heat_length_factor/state(1)
    expected(3,3)=expected(3,3)+geometry*phys%diff_pari*MIN(up(1,7),phys%T_fluxlim_maxi)**2.5d0
    expected(4,4)=expected(4,4)+geometry*phys%diff_pare*MIN(up(1,8),phys%T_fluxlim_maxe)**2.5d0
    switch%flux_limiter=.FALSE.
    CALL computeTauGaussPoints(up(1,:),state,b,n,1,xy,tau,diffusion)
    CALL close(tau,expected)
    CALL check_convective_spectrum(state,tau(1,1)-diffusion(1,1)*length_factor)
    original=tau
    switch%flux_limiter=.TRUE.
    CALL computeTauGaussPoints(up(1,:),state,b,n,1,xy,tau,diffusion)
    IF (ANY(tau/=original)) ERROR STOP 'tau depends on limiter'
    checks=checks+1
  END SUBROUTINE check_state

#ifdef TOR3D
  SUBROUTINE check_toroidal_faces()
    REAL*8 :: tau_at_original_angle(5,5)

    refElTor%ndeg=2;numer%ntor=8;numer%tmax=4.d0
    n=[0.d0,0.d0,1.d0]
    heat_length_factor=16.d0/xy(1)
    CALL check_state([.8d0,-.15d0,1.6d0,2.2d0,.1d0])
    n=-n
    CALL check_state([.8d0,-.15d0,1.6d0,2.2d0,.1d0])
    tau_at_original_angle=tau
    numer%tmax=2.d0
    CALL check_state([.8d0,-.15d0,1.6d0,2.2d0,.1d0])
    IF (ANY(tau/=tau_at_original_angle)) ERROR STOP 'toroidal end-face tau depends on tmax'
    checks=checks+1
    ! Changing the sector count or radius changes only the parallel heat factor.
    numer%ntor=16
    heat_length_factor=32.d0/xy(1)
    CALL check_state([.8d0,-.15d0,1.6d0,2.2d0,.1d0])
    xy(1)=2.d0*xy(1)
    heat_length_factor=32.d0/xy(1)
    CALL check_state([.8d0,-.15d0,1.6d0,2.2d0,.1d0])
    ! Cross-field stabilization uses the poloidal mesh scale on the end faces.
    Mesh%elemSize=2.d0*Mesh%elemSize
    length_factor=refElPol%ndeg/Mesh%elemSize(1)
    CALL check_state([.8d0,-.15d0,1.6d0,2.2d0,.1d0])
  END SUBROUTINE check_toroidal_faces
#endif

  SUBROUTINE check_convective_spectrum(state,advective_tau)
    REAL*8, INTENT(IN) :: state(5),advective_tau
    REAL*8 :: normal_jacobian(5,5),plasma(4,4),identity(4,4),polynomial(4,4)
    REAL*8 :: velocity,ion_energy,electron_energy,wave_speed,waves(4),scale
    INTEGER :: k

    velocity=state(2)/state(1)
    ion_energy=state(3)/state(1)-.5d0*velocity**2
    electron_energy=state(4)/state(1)
    IF (MIN(ion_energy,electron_energy)<=0.d0) RETURN
    wave_speed=SQRT(5.d0/3.d0*phys%Mref*(up(1,7)+up(1,8)))
    waves=bn*[velocity-wave_speed,velocity,velocity+wave_speed,5.d0/3.d0*velocity]
    IF (ABS(advective_tau-MAXVAL(ABS(waves)))>2.d-13*MAX(1.d0,ABS(advective_tau))) &
         ERROR STOP 'convective tau does not match characteristic speeds'

    CALL jacobianMatricesFace(state,bn,normal_jacobian)
    scale=MAX(1.d0,MAXVAL(ABS(normal_jacobian(1:4,1:4))),MAXVAL(ABS(waves)))
    plasma=normal_jacobian(1:4,1:4)/scale
    waves=waves/scale
    identity=0.d0
    DO k=1,4
      identity(k,k)=1.d0
    ENDDO
    ! The four proposed eigenvalues must annihilate the production flux block.
    polynomial=identity
    DO k=1,4
      polynomial=MATMUL(polynomial,plasma-waves(k)*identity)
    ENDDO
    IF (MAXVAL(ABS(polynomial))>2.d-12) ERROR STOP 'convection characteristic polynomial'
    checks=checks+2
  END SUBROUTINE check_convective_spectrum

  SUBROUTINE close(actual,reference)
    REAL*8, INTENT(IN) :: actual(:,:),reference(:,:)
    IF (MAXVAL(ABS(actual-reference)/MAX(1.d0,ABS(reference)))>2.d-13) &
         ERROR STOP 'stabilization coefficient value'
    checks=checks+1
  END SUBROUTINE close
END PROGRAM test_stabilization_values

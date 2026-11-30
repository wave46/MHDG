PROGRAM test_adaptive_transfer_limiter
  USE mpi, ONLY: MPI_INIT,MPI_FINALIZE,MPI_COMM_RANK,MPI_COMM_SIZE,MPI_COMM_WORLD
  USE MPI_OMP, ONLY: MPIvar
  USE globals
  USE reference_element, ONLY: create_reference_element,compute_shape_functions_at_points
  USE reference_element, ONLY: cell_area_weights
  USE adaptivity_transfer_limiter_module, ONLY: limit_transferred_state
  USE solver_status
  IMPLICIT NONE
  REAL*8, ALLOCATABLE :: u(:),q(:),basis(:,:,:),weights(:),saved_u(:),saved_q(:)
  REAL*8 :: point(1,2),before(5),after(5),r,s
  INTEGER :: i,n,ierr
  TYPE(solver_status_t) :: status
  CALL MPI_INIT(ierr)
  CALL MPI_COMM_RANK(MPI_COMM_WORLD,MPIvar%glob_id,ierr)
  CALL MPI_COMM_SIZE(MPI_COMM_WORLD,MPIvar%glob_size,ierr)
  Mesh%ndim=2
  Mesh%elemType=0
  Mesh%Nelems=1
#ifdef PARALL
  ALLOCATE(Mesh%loc2glob_el(1))
  Mesh%loc2glob_el=MPIvar%glob_id+1
#endif
  CALL create_reference_element(refElPol,2,8,verbose=0)
  n=refElPol%Nnodes2D
  Mesh%Nnodesperelem=n
  phys%neq=5
  phys%idx_rhon_eq=5
  switch%axisym=.TRUE.
  numer%check_neutral_positivity=.FALSE.
  ALLOCATE(Mesh%X(n,2),Mesh%T(1,n),u(5*n),q(10*n),basis(n,1,3))
  Mesh%X(:,1)=2.d0+0.2d0*refElPol%coord2d(:,1)
  Mesh%X(:,2)=0.2d0*refElPol%coord2d(:,2)
  Mesh%T(1,:)=[(i,i=1,n)]
  point(1,:)=[0.231d0,-0.712d0]
  CALL compute_shape_functions_at_points(refElPol,point,basis)
  DO i=1,n
     r=refElPol%coord2d(i,1)
     s=refElPol%coord2d(i,2)
     u(5*i-4:5*i)=[1.d0,0.d0,1.d0+1.2d0*r,(r-point(1,1))**2+(s-point(1,2))**2-1.d-5,-1.d0]
  ENDDO
  q=1.d0
  weights=cell_area_weights(refElPol,Mesh%X)*MATMUL(refElPol%N2D,Mesh%X(:,1))
  before=means()
  IF (DOT_PRODUCT(basis(:,1,1),u(4::5))>=0.d0) ERROR STOP 'fixture misses the interior pocket'
  CALL limit_transferred_state(u,q,status)
  IF (status%outcome/=solve_success) ERROR STOP 'positive means rejected'
  after=means()
  IF (MAXVAL(ABS(before-after))>2.d-12) ERROR STOP 'weighted means changed'
  IF (DOT_PRODUCT(basis(:,1,1),u(4::5))<=0.d0 .OR. MINVAL(u(3::5))<=0.d0) ERROR STOP 'negative plasma energy'
  IF (ANY(q(1::10)>=1.d0) .OR. ANY(q(7::10)>=1.d0)) ERROR STOP 'gradients not limited'
  IF (ANY(u(5::5)/=-1.d0) .OR. ANY(q(9::10)/=1.d0)) ERROR STOP 'neutral opt-out ignored'
  ! Reject a mean on one rank while the other rank has a repairable undershoot.
  u(5::5) = 1.d0 + 1.2d0*refElPol%coord2D(:,1)
  IF (MPIvar%glob_id==MPIvar%glob_size-1) u(5::5)=-1.d0
  saved_u=u
  saved_q=q
  numer%check_neutral_positivity=.TRUE.
  CALL limit_transferred_state(u,q,status)
  IF (status%outcome/=solve_retry) ERROR STOP 'negative neutral mean accepted'
  IF (ANY(u/=saved_u) .OR. ANY(q/=saved_q)) ERROR STOP 'partial correction after rejected transfer'
  u(5::5)=1.d0+1.2d0*refElPol%coord2D(:,1)
  before=means()
  CALL limit_transferred_state(u,q,status)
  IF (status%outcome/=solve_success .OR. MINVAL(u(5::5))<0.d0) ERROR STOP 'neutral undershoot not repaired'
  after=means()
  IF (ABS(before(5)-after(5))>2.d-12) ERROR STOP 'neutral mean changed'
  u(4::5)=-1.d0
  CALL limit_transferred_state(u,q,status)
  IF (status%outcome/=solve_retry) ERROR STOP 'negative electron mean accepted'
  DO i=1,n
     u(5*i-4:5*i)=[1.d0,0.d0,2.d0,3.d0,0.d0]
  ENDDO
  saved_u=u
  saved_q=q
  CALL limit_transferred_state(u,q,status)
  IF (status%outcome/=solve_success .OR. ANY(u/=saved_u) .OR. ANY(q/=saved_q)) ERROR STOP 'admissible state changed'
  ! Both scalar fields have a positive mean and vanish at the first vertex.
  u(4::5) = 2.d0 + refElPol%coord2D(:,1) + refElPol%coord2D(:,2)
  u(5::5) = u(4::5)
  saved_u = u
  CALL limit_transferred_state(u,q,status)
  IF (status%outcome/=solve_success .OR. ANY(u/=saved_u) .OR. ANY(q/=saved_q)) ERROR STOP 'zero scalar bound was damped'
  CALL check_neutral_interior_minimum()
  CALL check_neutral_face_minimum()
  CALL check_interior_ion_temperature()
  CALL check_coupled_ion_state()
  CALL check_projected_jump()
  CALL MPI_FINALIZE(ierr)
  PRINT *, 'Adaptive transfer limiter: P8 interior pocket, coupled ion energy, gradients and weighted means PASS'
CONTAINS
  SUBROUTINE check_neutral_interior_minimum()
    INTEGER :: face
    REAL*8 :: pocket(n)

    ! The same polynomial in electron energy and neutral density.
    pocket = (refElPol%coord2D(:,1)-point(1,1))**2 + (refElPol%coord2D(:,2)-point(1,2))**2 - 1.d-5
    IF (MINVAL(pocket)<=0.d0 .OR. MINVAL(MATMUL(refElPol%N2D,pocket))<=0.d0) ERROR STOP 'sampled interior pocket'
    DO face=1,3
       IF (MINVAL(MATMUL(refElPol%N1D,pocket(refElPol%face_nodes(face,:))))<=0.d0) ERROR STOP 'sampled face pocket'
    ENDDO
    IF (DOT_PRODUCT(basis(:,1,1),pocket)>=0.d0) ERROR STOP 'missing interior undershoot'
    u(4::5) = pocket
    u(5::5) = pocket
    q = 1.d0
    before = means()
    numer%check_neutral_positivity = .FALSE.
    CALL limit_transferred_state(u,q,status)
    IF (status%outcome/=solve_success .OR. ANY(u(5::5)/=pocket)) ERROR STOP 'neutral opt-out changed the pocket'
    numer%check_neutral_positivity = .TRUE.
    u(4::5) = pocket
    q = 1.d0
    CALL limit_transferred_state(u,q,status)
    IF (status%outcome/=solve_success .OR. DOT_PRODUCT(basis(:,1,1),u(5::5))<0.d0) &
         ERROR STOP 'negative neutral density survived between samples'
    IF (ANY(u(5::5)/=u(4::5)) .OR. ANY(q(9::10)/=q(7::10)) .OR. ANY(q(10::10)/=q(8::10))) &
         ERROR STOP 'electron and neutral pocket corrections differ'
    IF (ANY(q(9::10)>=1.d0) .OR. MAXVAL(ABS(means()-before))>2.d-12) &
         ERROR STOP 'neutral gradient or conserved mean incorrect'
  END SUBROUTINE check_neutral_interior_minimum

  SUBROUTINE check_neutral_face_minimum()
    INTEGER :: side_nodes(refElPol%Nnodes1D)
    REAL*8 :: center(2),distance_sq(n),depth
    INTEGER, PARAMETER :: face_point = 4

    ! Center a quadratic pocket on a face Gauss point, clear of all nodes and volume Gauss points.
    side_nodes = refElPol%face_nodes(2,:)
    center = MATMUL(refElPol%N1D(face_point,:),refElPol%coord2D(side_nodes,:))
    distance_sq = (refElPol%coord2D(:,1)-center(1))**2 + (refElPol%coord2D(:,2)-center(2))**2
    depth = 0.5d0*MIN(MINVAL(distance_sq),MINVAL(MATMUL(refElPol%N2D,distance_sq)))
    u(5::5) = distance_sq-depth
    IF (depth<=0.d0 .OR. DOT_PRODUCT(refElPol%N1D(face_point,:),u(5*side_nodes))>=0.d0) &
         ERROR STOP 'fixture misses face-only neutral undershoot'
    before = means()
    CALL limit_transferred_state(u,q,status)
    IF (status%outcome/=solve_success) ERROR STOP 'repairable neutral face minimum rejected'
    IF (DOT_PRODUCT(refElPol%N1D(face_point,:),u(5*side_nodes))<0.d0) ERROR STOP 'negative neutral face value survived'
    after = means()
    IF (ABS(after(5)-before(5))>2.d-12) ERROR STOP 'neutral face correction changed mean'
  END SUBROUTINE check_neutral_face_minimum

  SUBROUTINE check_interior_ion_temperature()
    REAL*8 :: offset_sq(n), thermal_at_nodes(n), thermal_at_gauss(refElPol%NGauss2D)
    REAL*8 :: thermal_on_face(refElPol%NGauss1D), thermal_at_center
    INTEGER :: node, face

    ! n_e=1 and parallel flux=2 make the kinetic energy density exactly two.
    offset_sq = (refElPol%coord2D(:,1)-point(1,1))**2 + (refElPol%coord2D(:,2)-point(1,2))**2
    DO node=1,n
       u(5*node-4:5*node) = [1.d0,2.d0,2.d0+offset_sq(node)-1.d-5,3.d0,1.d0]
    ENDDO
    thermal_at_nodes = u(3::5)-2.d0
    thermal_at_gauss = MATMUL(refElPol%N2D,thermal_at_nodes)
    IF (MINVAL(thermal_at_nodes)<=0.d0 .OR. MINVAL(thermal_at_gauss)<=0.d0) ERROR STOP 'fixture has sampled negative Ti'
    DO face=1,3
       thermal_on_face = MATMUL(refElPol%N1D,thermal_at_nodes(refElPol%face_nodes(face,:)))
       IF (MINVAL(thermal_on_face)<=0.d0) ERROR STOP 'fixture has sampled negative Ti on a face'
    ENDDO
    IF (DOT_PRODUCT(basis(:,1,1),thermal_at_nodes)>=0.d0) ERROR STOP 'fixture misses negative Ti between samples'

    q = 1.d0
    saved_u = u
    before = means()
    CALL limit_transferred_state(u,q,status)
    IF (status%outcome/=solve_success) ERROR STOP 'repairable interior Ti pocket rejected'
    thermal_at_center = DOT_PRODUCT(basis(:,1,1),u(3::5)) - 0.5d0*DOT_PRODUCT(basis(:,1,1),u(2::5))**2 &
                        /DOT_PRODUCT(basis(:,1,1),u(1::5))
    IF (thermal_at_center<=0.d0) ERROR STOP 'negative Ti survived between samples'
    IF (ANY(u(4::5)/=saved_u(4::5)) .OR. ANY(q(7::10)/=1.d0)) ERROR STOP 'interior ion correction changed electrons'
    IF (MAXVAL(ABS(means()-before))>2.d-12) ERROR STOP 'interior ion correction changed transferred means'

    ! A positive quadratic can have negative Bernstein coefficients on the parent.
    ! Subdivision resolves this minimum without damping an already admissible field.
    u = saved_u
    u(3::5) = 2.d0 + offset_sq + 1.d-2
    saved_u = u
    q = 1.d0
    CALL limit_transferred_state(u,q,status)
    IF (status%outcome/=solve_success .OR. ANY(u/=saved_u) .OR. ANY(q/=1.d0)) ERROR STOP 'unnecessary ion correction'
  END SUBROUTINE check_interior_ion_temperature

  SUBROUTINE check_coupled_ion_state()
    REAL*8 :: ion_state(3,n)
    INTEGER :: node

    ! All energy densities are positive, but the parallel flux makes Ti negative at a corner.
    DO node=1,n
       r=refElPol%coord2D(node,1)
       u(5*node-4:5*node)=[1.d0,2.d0*r,1.d0+0.1d0*r,4.d0+0.1d0*r,1.d0]
    ENDDO
    q=1.d0
    saved_u=u
    before=means()
    CALL limit_transferred_state(u,q,status)
    IF (status%outcome/=solve_success) ERROR STOP 'repairable ion flow rejected'
    DO node=1,n
       ion_state(:,node)=u(5*node-4:5*node-2)
    ENDDO
    IF (ANY(ion_state(3,:)<=0.5d0*ion_state(2,:)**2/ion_state(1,:))) ERROR STOP 'nonpositive Ti at solution nodes'
    IF (q(1)>=1.d0 .OR. ANY(q(2:6)/=q(1))) ERROR STOP 'ion fields must share a factor'
    IF (ANY(u(4::5)/=saved_u(4::5)) .OR. ANY(q(7::10)/=1.d0)) ERROR STOP 'ion correction changed electron energy'
    IF (MAXVAL(ABS(means()-before))>2.d-12) ERROR STOP 'ion correction changed transferred means'
  END SUBROUTINE check_coupled_ion_state

  ! Merge two constant, strictly positive P8 donor states onto one triangle.
  ! Interpolating their jump produces an undershoot between the target nodes.
  SUBROUTINE check_projected_jump()
    USE adaptivity_projection_module, ONLY: mesh_transfer_t
    TYPE(mesh_transfer_t) :: transfer
    REAL*8 :: donor_x(2*n,2), bary(n,3), vertices(3,2), midpoint(2)
    REAL*8 :: donor_u(10*n),donor_q(20*n)
    INTEGER :: cells(2,n),node

    bary(:,2:3)=(refElPol%coord2D+1.d0)/2.d0
    bary(:,1)=1.d0-SUM(bary(:,2:3),DIM=2)
    vertices=Mesh%X(1:3,:)
    midpoint=0.5d0*(vertices(1,:)+vertices(2,:))
    vertices(2,:)=midpoint
    donor_x(:n,:)=MATMUL(bary,vertices)
    vertices(1,:)=midpoint
    vertices(2,:)=Mesh%X(2,:)
    donor_x(n+1:,:)=MATMUL(bary,vertices)
    cells(1,:)=Mesh%T(1,:)
    cells(2,:)=cells(1,:)+n
    DO node=1,2*n
       donor_u(5*node-4:5*node)=[1.d0,0.d0,2.d0,MERGE(1.d0,100.d0,node<=n),1.d0]
    ENDDO
    donor_q=0.d0
    CALL transfer%build(cells,donor_x,Mesh%T,Mesh%X)
    CALL transfer%apply(donor_u,u,donor_q,q)
    IF (MINVAL(u(4::5))<=0.d0) ERROR STOP 'positive donor values expected at target nodes'
    IF (MINVAL(MATMUL(refElPol%N2D,u(4::5)))>=0.d0) ERROR STOP 'projection fixture has no undershoot'
    before=means()
    CALL limit_transferred_state(u,q,status)
    IF (status%outcome/=solve_success) ERROR STOP 'repairable projected jump rejected'
    IF (MINVAL(MATMUL(refElPol%N2D,u(4::5)))<=0.d0) ERROR STOP 'projected energy undershoot remains'
    IF (MAXVAL(ABS(means()-before))>2.d-12) ERROR STOP 'projected means changed'
  END SUBROUTINE check_projected_jump

  FUNCTION means() RESULT(mean)
    REAL*8 :: mean(5)
    mean=MATMUL(weights,MATMUL(refElPol%N2D,TRANSPOSE(RESHAPE(u,[5,n]))))/SUM(weights)
  END FUNCTION
END PROGRAM

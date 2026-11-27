#if defined(TEMPERATURE) && !defined(TOR3D)
MODULE adaptivity_transfer_limiter_module
  USE ieee_arithmetic, ONLY: ieee_is_finite
  USE globals, ONLY: refElPol,phys,Mesh,switch,adapt
  USE physics, ONLY: ion_internal_energy_density
  USE LinearAlgebra, ONLY: invert_matrix
  USE reference_element, ONLY: cell_area_weights
  USE solver_status, ONLY: solver_status_t,solve_retry,solve_fatal,solve_success,agree_solver_status
  IMPLICIT NONE
  PRIVATE
  PUBLIC :: limit_transferred_state
  INTEGER, PARAMETER :: max_subdivisions = 4
  REAL*8, PARAMETER :: margin = 1.d-10 ! Fraction of the cell mean retained at a limited extremum
CONTAINS
  SUBROUTINE limit_transferred_state(u,q,status)
    REAL*8, INTENT(INOUT), CONTIGUOUS, TARGET :: u(:),q(:)
    TYPE(solver_status_t), INTENT(OUT) :: status
    REAL*8, POINTER :: state(:,:,:),gradient(:,:,:,:)
    REAL*8, ALLOCATABLE :: means(:,:), factors(:,:)
    INTEGER :: nodes

    IF (refElPol%elemType/=0) THEN
       status = solver_status_t(solve_fatal,0,'The transfer correction requires triangular elements')
       RETURN
    ENDIF

    nodes = Mesh%Nnodesperelem
    state(1:phys%neq,1:nodes,1:Mesh%Nelems) => u
    gradient(1:2,1:phys%neq,1:nodes,1:Mesh%Nelems) => q
    ALLOCATE(means(phys%neq,Mesh%Nelems),factors(phys%neq,Mesh%Nelems))

    CALL plan_cell_corrections(state,means,factors,status)
    IF (status%outcome/=solve_success) RETURN
    CALL apply_cell_corrections(state,gradient,means,factors)
  END SUBROUTINE limit_transferred_state

  SUBROUTINE plan_cell_corrections(state,means,factors,status)
    REAL*8, INTENT(IN) :: state(:,:,:)
    REAL*8, INTENT(OUT) :: means(:,:),factors(:,:)
    TYPE(solver_status_t), INTENT(OUT) :: status
    REAL*8, ALLOCATABLE :: to_bernstein(:,:),children(:,:,:)
    INTEGER :: cell, rejected_cell
    LOGICAL :: valid

    CALL build_bernstein_transforms(to_bernstein,children)
    rejected_cell = 0
    DO cell=1,Mesh%Nelems
       CALL cell_scaling_factors(Mesh%X(Mesh%T(cell,:),:),TRANSPOSE(state(:,:,cell)), &
            to_bernstein,children,means(:,cell),factors(:,cell),valid)
       IF (.NOT.valid) THEN
          rejected_cell = cell
          EXIT
       ENDIF
    ENDDO
    CALL agree_transfer_status(rejected_cell,status)
  END SUBROUTINE plan_cell_corrections

  SUBROUTINE apply_cell_corrections(state,gradient,means,factors)
    REAL*8, INTENT(INOUT) :: state(:,:,:),gradient(:,:,:,:)
    REAL*8, INTENT(IN) :: means(:,:),factors(:,:)
    REAL*8 :: mean, theta
    INTEGER :: cell, field

    DO cell=1,SIZE(state,3)
       DO field=1,SIZE(state,1)
          theta = factors(field,cell)
          IF (theta==1.d0) CYCLE
          mean = means(field,cell)
          state(field,:,cell) = mean + theta*(state(field,:,cell)-mean)
          gradient(:,field,:,cell) = theta*gradient(:,field,:,cell)
       ENDDO
    ENDDO
  END SUBROUTINE apply_cell_corrections

  ! All ranks decide before any rank modifies its projected state.
  SUBROUTINE agree_transfer_status(rejected_cell,status)
    INTEGER, INTENT(IN) :: rejected_cell
    TYPE(solver_status_t), INTENT(OUT) :: status
    INTEGER :: cell

    status = solver_status_t()
    IF (rejected_cell>0) THEN
       cell = rejected_cell
#ifdef PARALL
       cell = Mesh%loc2glob_el(rejected_cell)
#endif
       status%outcome = solve_retry
       WRITE(status%message,'(A,I0)') 'Inadmissible transferred state or conservative mean in element ',cell
    ENDIF
#ifdef PARALL
    CALL agree_solver_status(status)
#endif
  END SUBROUTINE agree_transfer_status

  SUBROUTINE cell_scaling_factors(x,state,to_bernstein,children,mean,factor,valid)
    REAL*8, INTENT(IN) :: x(:,:),state(:,:),to_bernstein(:,:),children(:,:,:)
    REAL*8, INTENT(OUT) :: mean(:),factor(:)
    LOGICAL, INTENT(OUT) :: valid
    REAL*8 :: volume_state(refElPol%NGauss2D,SIZE(state,2))
    REAL*8 :: controls(SIZE(state,1),4)
    INTEGER :: neutral

    neutral = MERGE(phys%idx_rhon_eq,0,adapt%check_neutral_positivity)
    valid = ALL(ieee_is_finite(state))
    IF (.NOT.valid) RETURN
    volume_state = MATMUL(refElPol%N2D,state)
    CALL check_cell_mean(x,volume_state,neutral,mean,valid)
    IF (.NOT.valid) RETURN

    controls = MATMUL(to_bernstein,state(:,1:4))
    factor = 1.d0
    factor(1:3) = bernstein_scaling_factor(controls(:,1:3),mean(1:3),children,max_subdivisions)
    factor(4)   = bernstein_scaling_factor(controls(:,4:4),mean(4:4),children,max_subdivisions)
    IF (neutral>0) CALL neutral_scaling_factor(state(:,neutral),volume_state(:,neutral),mean(neutral),factor(neutral),valid)
  END SUBROUTINE cell_scaling_factors

  ! A correction about the mean is possible only if the mean itself is physical.
  SUBROUTINE check_cell_mean(x,volume_state,neutral,mean,valid)
    REAL*8, INTENT(IN) :: x(:,:),volume_state(:,:)
    INTEGER, INTENT(IN) :: neutral
    REAL*8, INTENT(OUT) :: mean(:)
    LOGICAL, INTENT(OUT) :: valid
    REAL*8 :: weights(refElPol%NGauss2D)

    valid = .FALSE.
    weights = cell_area_weights(refElPol,x)
    IF (switch%axisym) weights = weights*MATMUL(refElPol%N2D,x(:,1))
    IF (.NOT.ALL(weights>0.d0)) RETURN
    mean = MATMUL(weights,volume_state)/SUM(weights)
    IF (.NOT.ALL(ieee_is_finite(mean))) RETURN
    IF (mean(1)<=0.d0) RETURN
    valid = ion_internal_energy_density(mean(1),mean(2),mean(3))>0.d0 .AND. mean(4)>0.d0
    IF (neutral>0) valid = valid .AND. mean(neutral)>=0.d0
  END SUBROUTINE check_cell_mean

  SUBROUTINE neutral_scaling_factor(nodal,volume,mean,factor,valid)
    REAL*8, INTENT(IN) :: nodal(:),volume(:),mean
    REAL*8, INTENT(OUT) :: factor
    LOGICAL, INTENT(OUT) :: valid
    REAL*8 :: face_values(refElPol%NGauss1D,3),lower_bound
    INTEGER :: face

    DO face=1,3
       face_values(:,face) = MATMUL(refElPol%N1D,nodal(refElPol%face_nodes(face,:)))
    ENDDO
    valid = ALL(ieee_is_finite(face_values))
    IF (.NOT.valid) RETURN
    lower_bound = MIN(MINVAL(nodal),MINVAL(volume),MINVAL(face_values))
    factor = scalar_scaling_factor(mean,lower_bound,strictly_positive=.FALSE.)
  END SUBROUTINE neutral_scaling_factor

  PURE REAL*8 FUNCTION scalar_scaling_factor(mean,lower_bound,strictly_positive) RESULT(factor)
    REAL*8, INTENT(IN) :: mean,lower_bound
    LOGICAL, INTENT(IN) :: strictly_positive

    factor = 1.d0
    IF (lower_bound<0.d0 .OR. (strictly_positive .AND. lower_bound==0.d0)) &
         factor = (1.d0-margin)*mean/(mean-lower_bound)
  END FUNCTION scalar_scaling_factor

  ! A patch is admissible if every Bernstein control is admissible.
  ! Subdivide an inconclusive patch before damping the polynomial about its cell mean.
  PURE RECURSIVE FUNCTION bernstein_scaling_factor(coeff,mean,children,depth) RESULT(factor)
    REAL*8, INTENT(IN) :: coeff(:,:),mean(:),children(:,:,:)
    INTEGER, INTENT(IN) :: depth
    REAL*8 :: factor,lower_bound
    INTEGER :: child

    factor = 1.d0
    IF (SIZE(mean)==1) THEN  ! Electron energy density
       lower_bound = MINVAL(coeff(:,1))
       IF (lower_bound>0.d0) RETURN
       IF (depth==0) factor = scalar_scaling_factor(mean(1),lower_bound,strictly_positive=.TRUE.)
    ELSE  ! Coupled ion state: density, parallel flux and total ion energy density
       IF (ion_controls_are_positive(coeff,0.d0,0.d0)) RETURN
       IF (depth==0) factor = scale_ion_controls(coeff,mean)
    ENDIF
    IF (depth==0) RETURN

    DO child=1,4
       factor = MIN(factor,bernstein_scaling_factor(MATMUL(children(:,:,child),coeff),mean,children,depth-1))
    ENDDO
  END FUNCTION bernstein_scaling_factor

  PURE LOGICAL FUNCTION ion_controls_are_positive(controls,density_floor,thermal_floor) RESULT(positive)
    REAL*8, INTENT(IN) :: controls(:,:),density_floor,thermal_floor

    positive = ALL(controls(:,1)>density_floor)
    IF (positive) positive = ALL(ion_internal_energy_density(controls(:,1),controls(:,2),controls(:,3))>thermal_floor)
  END FUNCTION ion_controls_are_positive

  ! Find one factor for all three ion fields on this subtriangle, about the original cell mean.
  PURE REAL*8 FUNCTION scale_ion_controls(coeff,mean) RESULT(factor)
    REAL*8, INTENT(IN) :: coeff(:,:),mean(:)
    REAL*8 :: mean_state(SIZE(coeff,1),3),delta(SIZE(coeff,1),3)
    REAL*8 :: density_floor,thermal_floor,low,high,trial
    INTEGER :: k

    mean_state = SPREAD(mean,1,SIZE(coeff,1))
    delta = coeff-mean_state
    density_floor = margin*mean(1)
    thermal_floor = margin*ion_internal_energy_density(mean(1),mean(2),mean(3))
    low = 0.d0
    high = 1.d0
    DO k=1,DIGITS(low)+2
       trial = 0.5d0*(low+high)
       IF (ion_controls_are_positive(mean_state+trial*delta,density_floor,thermal_floor)) THEN
          low = trial
       ELSE
          high = trial
       ENDIF
    ENDDO
    factor = low
  END FUNCTION scale_ion_controls

  SUBROUTINE build_bernstein_transforms(to_bernstein,children)
    REAL*8, ALLOCATABLE, INTENT(OUT) :: to_bernstein(:,:), children(:,:,:)
    REAL*8 :: barycentric(refElPol%Nnodes2D,3),basis(refElPol%Nnodes2D,refElPol%Nnodes2D)
    REAL*8 :: subtriangle(3,3),vertices(3,6)
    INTEGER, PARAMETER :: child(3,4) = RESHAPE([1,4,6,4,2,5,6,5,3,5,6,4],[3,4])
    INTEGER :: n, i
    n = refElPol%Nnodes2D
    barycentric(:,2:) = (refElPol%coord2d+1.d0)/2.d0
    barycentric(:,1) = 1.d0-SUM(barycentric(:,2:),DIM=2)
    ALLOCATE(to_bernstein(n,n),children(n,n,4))
    basis = bernstein_basis(barycentric,refElPol%nDeg)
    CALL invert_matrix(basis,to_bernstein)
    vertices(:,:3) = TRANSPOSE(barycentric(:3,:))
    DO i=1,3
       vertices(:,i+3) = 0.5d0*(vertices(:,i)+vertices(:,MOD(i,3)+1))
    ENDDO
    DO i=1,4
       subtriangle = TRANSPOSE(vertices(:,child(:,i)))
       children(:,:,i) = MATMUL(to_bernstein,bernstein_basis(MATMUL(barycentric,subtriangle),refElPol%nDeg))
    ENDDO
  END SUBROUTINE build_bernstein_transforms

  PURE FUNCTION bernstein_basis(b,p) RESULT(basis)
    REAL*8, INTENT(IN) :: b(:,:)
    INTEGER, INTENT(IN) :: p
    REAL*8 :: basis(SIZE(b,1),(p+1)*(p+2)/2),factorial(0:p)
    INTEGER :: i,j,k,column
    factorial(0) = 1.d0
    DO i=1,p
       factorial(i) = factorial(i-1)*i
    ENDDO
    column = 0
    DO i=0,p
       DO j=0,p-i
          k = p-i-j
          column = column+1
          basis(:,column) = factorial(p)/(factorial(i)*factorial(j)*factorial(k))*b(:,1)**i*b(:,2)**j*b(:,3)**k
       ENDDO
    ENDDO
  END FUNCTION bernstein_basis
END MODULE
#endif

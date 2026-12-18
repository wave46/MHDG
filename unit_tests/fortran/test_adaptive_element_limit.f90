PROGRAM test_adaptive_element_limit
  USE globals
  USE initialization, ONLY: init_sim
  USE input_reader, ONLY: read_input
  USE MPI_OMP, ONLY: MPIvar
  USE mpi, ONLY: MPI_INIT, MPI_FINALIZE, MPI_COMM_RANK, MPI_COMM_SIZE, MPI_COMM_WORLD, MPI_BCAST, MPI_INTEGER
  USE iso_c_binding, ONLY: c_size_t
  USE gmsh, ONLY: gmsh_t
  USE reference_element, ONLY: create_reference_element
  USE adaptivity_common_module, ONLY: gmsh_create_from_widths, save_copy_new_mesh
  USE adaptivity_alignment_module, ONLY: checkpoint_vertex_shapes
  USE adaptivity_general_module, ONLY: adaptively_refine_mesh
  USE Main_utils, ONLY: adaptivity, mesh_name, order, count_adapt, restart_adapt, ir, Mesh_prec, &
       recover_newton_divergence, recover_newton_domain_failure, divergence_checkpoint_available, &
       divergence_refinements, uiter_best, qiter_best, update_newton_checkpoint_and_refine, &
       physical_iterate_valid, errNR, errNR_adapt, ir_check
  USE solver_status, ONLY: solver_status_t, solve_success, solve_retry
  IMPLICIT NONE
  TYPE(solver_status_t) :: status
  TYPE(gmsh_t) :: mesh_reader
  INTEGER(c_size_t), ALLOCATABLE :: tags(:), nodes(:)
  REAL*8, ALLOCATABLE :: samples(:,:)
  REAL*8 :: coordinates(4,2), old_time
  INTEGER :: ierr, e, node, candidate_count, old_it, old_ik, old_nt
  REAL*8 :: dt
  INTEGER :: nts
  LOGICAL :: recovered
  CHARACTER(LEN=20) :: mode

  CALL MPI_INIT(ierr)
  CALL MPI_COMM_RANK(MPI_COMM_WORLD,MPIvar%glob_id,ierr)
  CALL MPI_COMM_SIZE(MPI_COMM_WORLD,MPIvar%glob_size,ierr)
  CALL get_command_argument(1,mode)
  adapt%evaluator = 1
  SELECT CASE (mode)
  CASE ('aligned','native','cap1','off','combined','gradient_aligned','gradient_cap1','gradient_off', &
        'curve_repair','curve_cap','curve_exhausted','curve_disabled','curve_limited','curve_extended', &
        'curve_iso','curve_iso_disabled')
     CALL read_input()
     CALL init_sim(nts,dt)
     IF (mode=='aligned') THEN
        IF (SIZE(adapt%gradient_fields)/=4) ERROR STOP 'default field count for neutral model'
        IF (ANY(adapt%gradient_fields/=[1,7,8,11])) ERROR STOP 'default density and temperature fields'
     ENDIF
     IF (adapt%align_mesh .NEQV. (mode=='aligned' .OR. mode=='native' .OR. mode=='combined' .OR. mode=='gradient_aligned' .OR. &
          (INDEX(mode,'curve_')==1 .AND. INDEX(mode,'curve_iso')/=1))) ERROR STOP 'wrong mesh mode from ADAPT_LST'
     IF (mode=='native' .AND. adapt%alignment_max_stretch/=20.d0) ERROR STOP 'default stretch'
     DEALLOCATE(adapt%n_quant_ind)
  END SELECT
  ! These mesher fixtures supply synthetic nodal fields without a background flux grid.
  input%field_direction_from_element_flux=.FALSE.
  utils%timing = .FALSE.
  utils%printint = 0
  Mesh%ndim = 2
  Mesh%elemType = 0
  Mesh%Nelems = 2
  Mesh%Nnodes = 4
  Mesh%Nnodesperelem = 3
  Mesh%Nnodesperface = 2
  Mesh%Nfaces = 5
  Mesh%Nintfaces = 1
  Mesh%Nextfaces = 4
  Mesh%ndir = 0
  ALLOCATE(Mesh%X(4,2),Mesh%T(2,3))
  coordinates(:,1) = [1.d0,1.1d0,1.1d0,1.d0]
  coordinates(:,2) = [0.d0,0.d0,0.1d0,0.1d0]
  Mesh%X = coordinates
  ALLOCATE(Mesh%Tb(4,2))
  Mesh%Tb(:,1) = [1,2,3,4]
  Mesh%Tb(:,2) = [2,3,4,1]
  Mesh%T(1,:) = [1,2,3]
  Mesh%T(2,:) = [1,3,4]
#ifdef PARALL
  Mesh%Nel_glob = 2
  Mesh%Nno_glob = 4
  Mesh%Nintfaces_glob = 1
  Mesh%Nextfaces_glob = 4
  ALLOCATE(Mesh%ghostFaces(5),Mesh%loc2glob_fa(5))
  Mesh%loc2glob_fa = [1,2,3,4,5]
  Mesh%ghostFaces(1:3) = MERGE(0,1,MPIvar%glob_id==0)
  Mesh%ghostFaces(4:5) = MERGE(0,1,MPIvar%glob_id==MOD(1,MPIvar%glob_size))
  ALLOCATE(Mesh%ghostElems(2),Mesh%loc2glob_el(2),Mesh%loc2glob_nodes(4))
  ! Each rank also holds the other triangle as a ghost.
  DO e=1,2
     Mesh%ghostElems(e) = MERGE(0,1,MOD(e-1,MPIvar%glob_size) == MPIvar%glob_id)
  ENDDO
  Mesh%loc2glob_el = [1,2]
  Mesh%loc2glob_nodes = [1,2,3,4]
#endif
  CALL create_reference_element(refElPol,2,1,verbose=0)
  phys%neq = 5
  phys%npv = 11
  phys%Mref = 1.d0
  phys%idx_rhon_eq = 5
  phys%idx_rhon_pv = 11
  ALLOCATE(sol%u(30),sol%q(60),sol%u_conv(30),sol%q_conv(60))
  DO node=1,6
     sol%u(5*node-4:5*node) = [1.d0,0.d0,3.d0,3.d0,0.1d0]
  ENDDO
  sol%q = 0.d0
  sol%u_conv = sol%u
  sol%q_conv = sol%q
  adapt%adaptivity = .TRUE.
  adapt%shockcp_adapt = 1
  adapt%quant_ind = 1
  adapt%thr_ind = 1.d-8
  ALLOCATE(adapt%n_quant_ind(1))
  adapt%n_quant_ind = [1]
  adapt%geometry_path = 'square.geo'
  mesh_name = './res/cap_mesh'
  order = 1

  ! Exercise real generation with unlimited, exact and oversized candidate limits.
  IF (INDEX(mode,'curve_')==1) THEN
     CALL check_boundary_repair()
  ELSEIF (mode == 'aligned') THEN
     IF (MPIvar%glob_id==0) THEN
        ! The long axis is (1,1); the short width is 5 mm.
        IF (adapt%alignment_max_stretch/=3.d0) ERROR STOP 'explicit stretch'
        samples = SPREAD([5.d0,-4.d0,5.d0]/9.d0,2,4)
        adapt%max_elements = 5000
        CALL gmsh_create_from_widths([.005d0,.005d0,.005d0,.005d0],coordinates,Mesh%T,Mesh%Tb,8,status,samples)
        IF (status%outcome/=solve_success) ERROR STOP 'directional P8 candidate rejected'
        CALL mesh_reader%initialize()
        CALL mesh_reader%option%setNumber('General.Verbosity',0.d0)
        CALL mesh_reader%open('./res/temp.msh')
        CALL mesh_reader%model%mesh%getElementsByType(mesh_reader%model%mesh%getElementType('Triangle',8),tags,nodes)
        candidate_count = SIZE(tags)
        CALL mesh_reader%finalize()
        IF (candidate_count<=1) ERROR STOP 'missing P8 triangles'
        CALL save_copy_new_mesh(mesh_name,1)
        adapt%max_elements = 1
        CALL gmsh_create_from_widths([.005d0,.005d0,.005d0,.005d0],coordinates,Mesh%T,Mesh%Tb,8,status,samples)
        CALL assert_cap_rejection(status)
     ENDIF
  ELSEIF (mode == 'native') THEN
     CALL check_native_alignment()
  ELSEIF (INDEX(mode,'gradient_')==1 .OR. mode=='combined') THEN
     phys%lscale = 1.d0
     sol%q_conv(7::10) = 480.d0
     sol%q_conv(8::10) = -480.d0
     IF (mode=='gradient_aligned') CALL check_gradient_metric()
     CALL adaptively_refine_mesh(mesh_name,1,8,status)
     IF (status%outcome/=solve_success) ERROR STOP 'gradient-length remesh from input'
     sol%q_conv = 0.d0
     ! Only the second donor triangle now has a density reconstruction error.
     IF (mode=='combined') sol%q(31::10) = 20.d0
     CALL adaptively_refine_mesh(mesh_name,2,8,status)
     IF (status%outcome/=solve_success) ERROR STOP 'uniform-field remesh from input'
  ELSEIF (mode=='off' .OR. mode=='cap1') THEN
     CALL adaptively_refine_mesh(mesh_name,1,8,status)
     IF (status%outcome/=solve_success) ERROR STOP 'isotropic remesh from input'
  ELSEIF (mode == 'generate') THEN
     IF (adapt%max_elements /= 0) ERROR STOP 'limit must be optional by default'
     ! Both local spellings must produce numbered copies in res/.
     mesh_name = 'cap_mesh'
     CALL adaptively_refine_mesh(mesh_name,1,order,status)
     IF (status%outcome /= solve_success) ERROR STOP 'unlimited candidate rejected'
     IF (MPIvar%glob_id == 0) THEN
        CALL mesh_reader%initialize()
        CALL mesh_reader%option%setNumber('General.Verbosity',0.d0)
        CALL mesh_reader%open('./res/temp.msh')
        CALL mesh_reader%model%mesh%getElementsByType(2,tags,nodes)
        candidate_count = SIZE(tags)
        DEALLOCATE(tags,nodes)
        CALL mesh_reader%finalize()
     ENDIF
     CALL MPI_BCAST(candidate_count,1,MPI_INTEGER,0,MPI_COMM_WORLD,ierr)
     IF (candidate_count <= 1) ERROR STOP 'fixture must exceed one triangle'
     adapt%max_elements = candidate_count
     mesh_name = './cap_mesh'
     CALL adaptively_refine_mesh(mesh_name,2,8,status)
     IF (status%outcome /= solve_success) ERROR STOP 'exact-cap high-order candidate rejected'
     IF (MPIvar%glob_id == 0) THEN
        CALL mesh_reader%initialize()
        CALL mesh_reader%option%setNumber('General.Verbosity',0.d0)
        CALL mesh_reader%open('./res/cap_mesh_n2.msh')
        CALL mesh_reader%model%mesh%getElementsByType(mesh_reader%model%mesh%getElementType('Triangle',8),tags,nodes)
        IF (SIZE(tags) /= candidate_count) ERROR STOP 'cap counted boundary elements or high-order nodes'
        DEALLOCATE(tags,nodes)
        CALL mesh_reader%finalize()
     ENDIF
     adapt%max_elements = candidate_count-1
     CALL adaptively_refine_mesh(mesh_name,3,order,status)
     CALL assert_cap_rejection(status)
     ! Candidate generation must never install a mesh, including accepted candidates.
     IF (ANY(Mesh%X /= coordinates) .OR. Mesh%Nelems /= 2) ERROR STOP 'candidate changed active mesh'
  ELSE
     adapt%max_elements = 1
     phys%lscale = 0.01d0
     Mesh%X = coordinates/phys%lscale
     coordinates = Mesh%X
     ALLOCATE(phys%B(4,3))
     phys%B = 17.d0
     count_adapt = 0
     ir = 2
     restart_adapt = .TRUE.
     time%legacy_input = .TRUE.
     time%t = 0.3d0
     time%dt = 0.1d0
     time%it = 3
     time%ik = 3
     sol%Nt = 3
     old_time = time%t
     old_it = time%it
     old_ik = time%ik
     old_nt = sol%Nt
     IF (mode == 'periodic') THEN
        CALL adaptivity()
        ERROR STOP 'periodic cap failure was ignored'
     ENDIF
     CALL adaptivity(status=status)
     CALL assert_cap_rejection(status)
     IF (.NOT. restart_adapt) ERROR STOP 'rejected restart adaptation consumed'
     IF (ABS(time%t-old_time) > 1.d-14 .OR. time%it /= old_it .OR. &
         time%ik /= old_ik .OR. sol%Nt /= old_nt) ERROR STOP 'rejected adaptation advanced legacy clock'
     IF (MAXVAL(ABS(Mesh%X-coordinates)) > 1.d-12) ERROR STOP 'rejected mesh changed coordinate units'
     IF (MAXVAL(ABS(Mesh_prec%X-coordinates)) > 1.d-12) ERROR STOP 'previous mesh changed coordinate units'
     IF (Mesh%Nelems /= 2 .OR. count_adapt /= 0) ERROR STOP 'rejected mesh installed or counted'
     IF (.NOT. ASSOCIATED(phys%B)) ERROR STOP 'rejection freed current field'
     IF (ANY(phys%B /= 17.d0)) ERROR STOP 'rejection modified current field'

     ! Divergence and source-domain recovery must propagate the cap reason.
     restart_adapt = .FALSE.
     adapt%div_adapt = .TRUE.
     divergence_checkpoint_available = .TRUE.
     divergence_refinements = 0
     ALLOCATE(uiter_best, SOURCE=sol%u)
     ALLOCATE(qiter_best, SOURCE=sol%q)
     status = solver_status_t()
     recovered = recover_newton_divergence(status=status)
     IF (recovered) ERROR STOP 'oversized divergence recovery reported success'
     CALL assert_cap_rejection(status)
     status = solver_status_t(solve_retry,0,'Original source-domain failure')
     recovered = recover_newton_domain_failure(status,.FALSE.)
     IF (recovered) ERROR STOP 'oversized source-domain recovery reported success'
     CALL assert_cap_rejection(status)

     ! Ordinary in-Newton remeshing must also return before consuming the rejection.
     adapt%osc_adapt = .FALSE.
     adapt%NR_adapt = .TRUE.
     adapt%freq_NR_adapt = 1
     physical_iterate_valid = .FALSE.
     errNR = 1.d0
     errNR_adapt = 0.5d0
     ir_check = 7
     CALL update_newton_checkpoint_and_refine(status)
     CALL assert_cap_rejection(status)
     IF (ir /= 2 .OR. ir_check /= 7) ERROR STOP 'rejected Newton mesh reset iteration'
  ENDIF
  IF (MPIvar%glob_id == 0) WRITE(*,'(A)') 'ADAPTIVE_ELEMENT_LIMIT_PASS'
  CALL MPI_FINALIZE(ierr)
CONTAINS
  SUBROUTINE check_gradient_metric()
    USE adaptivity_general_module, ONLY: calculate_mesh_targets
    USE adaptivity_common_module, ONLY: vertex_target_widths
    REAL*8, ALLOCATABLE :: shape(:,:), gradient_width(:), estimator_targets(:)
    REAL*8 :: cell_targets(2), width(4), expected_width
    ! grad(log Te) = (160,-160) /m. At cap 10 the normalized shape has
    ! eigenvalues 1 along (1,-1) and 0.01 along (1,1).
    CALL calculate_mesh_targets(8,cell_targets,shape,gradient_width,estimator_targets)
    CALL vertex_target_widths(cell_targets,Mesh%T,width,gradient_width)
    expected_width = 8.d0*0.10d0/(160.d0*SQRT(2.d0))
    expected_width = MAX(adapt%mesh_size_min,MIN(adapt%mesh_size_max,expected_width))
    IF (.NOT.ALL(ABS(width-expected_width)<1.d-12)) ERROR STOP 'wrong gradient width at a square corner'
    IF (.NOT.ALL(ABS(shape-SPREAD([0.505d0,-0.495d0,0.505d0],2,4))<1.d-12)) &
         ERROR STOP 'wrong gradient shape at a square corner'
  END SUBROUTINE check_gradient_metric

  SUBROUTINE check_boundary_repair()
    REAL*8, ALLOCATABLE :: quality(:)
    INTEGER :: element_type

    phys%lscale = 1.d0
    adapt%gradient_fields = [8]
    adapt%mesh_size_min = 0.04d0
    adapt%mesh_size_max = 0.04d0
    IF (mode=='curve_cap') adapt%max_elements = 20
    CALL adaptively_refine_mesh(mesh_name,1,8,status)
    SELECT CASE (mode)
    CASE ('curve_repair','curve_extended','curve_iso')
       IF (status%outcome/=solve_success) ERROR STOP 'repairable curved candidate rejected'
       IF (MPIvar%glob_id/=0) RETURN
       CALL mesh_reader%initialize(readConfigFiles=.FALSE.)
       CALL mesh_reader%option%setNumber('General.Verbosity',0.d0)
       CALL mesh_reader%open('./res/cap_mesh_n1.msh')
       element_type = mesh_reader%model%mesh%getElementType('Triangle',8)
       CALL mesh_reader%model%mesh%getElementsByType(element_type,tags,nodes)
       CALL mesh_reader%model%mesh%getElementQualities(tags,quality,'minSJ')
       IF (SIZE(tags)==0 .OR. .NOT.ALL(quality>0.d0)) ERROR STOP 'published a folded P8 candidate'
       element_type = mesh_reader%model%mesh%getElementType('Line',8)
       CALL mesh_reader%model%mesh%getElementsByType(element_type,tags,nodes,tag=1)
       IF (SIZE(tags)<=1) ERROR STOP 'folded wall edge was not split'
       CALL mesh_reader%finalize()
    CASE ('curve_cap')
       CALL assert_cap_rejection(status)
    CASE ('curve_disabled','curve_iso_disabled')
       IF (status%outcome/=solve_retry .OR. INDEX(status%message,'after 0 boundary repairs')==0) &
            ERROR STOP 'zero retries must still check the initial mesh'
    CASE ('curve_limited')
       IF (status%outcome/=solve_retry .OR. INDEX(status%message,'after 2 boundary repairs')==0) &
            ERROR STOP 'configured two-repair budget exceeded'
    CASE ('curve_exhausted')
       IF (status%outcome/=solve_retry .OR. INDEX(status%message,'after 1 boundary repairs')==0) &
            ERROR STOP 'folded candidate must stop after one repair'
    END SELECT
  END SUBROUTINE check_boundary_repair

  SUBROUTINE check_native_alignment()
    REAL*8, ALLOCATABLE :: shape(:,:)
    REAL*8, POINTER :: saved_q(:,:,:,:), live_q(:,:,:,:)
    INTEGER :: cell
    IF (SIZE(adapt%gradient_fields)/=1 .OR. ANY(adapt%gradient_fields/=6)) ERROR STOP 'selected electron pressure'
    phys%lscale = 1.d0
    saved_q(1:2,1:5,1:3,1:2) => sol%q_conv
    live_q(1:2,1:5,1:3,1:2) => sol%q
    saved_q(2,4,:,:) = 2.d0 ! checkpoint electron pressure varies in y
    live_q(1,4,:,:) = 8.d0  ! current iterate varies in x
#ifdef PARALL
    DO cell=1,Mesh%Nelems
       IF (Mesh%ghostElems(cell)/=0) saved_q(1,4,:,cell) = 10.d0
    END DO
#endif
    CALL checkpoint_vertex_shapes(shape)
    IF (MAXVAL(ABS(shape-SPREAD([0.0025d0,0.d0,1.d0],2,4)))>1.d-12) ERROR STOP 'checkpoint axes or ghost ownership'
    adapt%evaluator = 2
    adapt%param_est = [6]
    adapt%tol_est = 1.d-4
    CALL adaptively_refine_mesh(mesh_name,1,order,status)
    IF (status%outcome/=solve_success) ERROR STOP 'native checkpoint remesh'
    adapt%max_elements=1
    CALL adaptively_refine_mesh(mesh_name,2,order,status)
    CALL assert_cap_rejection(status)

    ! Rotate the second cell's gradient. Only the shared corners become isotropic.
    saved_q(1,4,:,2) = 2.d0
    saved_q(2,4,:,2) = 0.d0
    CALL checkpoint_vertex_shapes(shape)
    IF (MAXVAL(ABS(shape(:,[1,3])-SPREAD([1.d0,0.d0,1.d0],2,2)))>1.d-12) ERROR STOP 'shared corner mean'
    IF (MAXVAL(ABS(shape(:,2)-[0.0025d0,0.d0,1.d0]))>1.d-12) ERROR STOP 'first cell corner'
    IF (MAXVAL(ABS(shape(:,4)-[1.d0,0.d0,0.0025d0]))>1.d-12) ERROR STOP 'second cell corner'
  END SUBROUTINE

  SUBROUTINE assert_cap_rejection(rejection)
    TYPE(solver_status_t), INTENT(IN) :: rejection
    IF (rejection%outcome /= solve_retry) ERROR STOP 'cap failure is not retryable'
    IF (INDEX(rejection%message,'Adaptive mesh exceeds max_elements: candidate=') /= 1 .OR. &
        INDEX(rejection%message,', limit=') == 0) ERROR STOP 'cap rejection reason lost or differs between ranks'
  END SUBROUTINE assert_cap_rejection
END PROGRAM test_adaptive_element_limit

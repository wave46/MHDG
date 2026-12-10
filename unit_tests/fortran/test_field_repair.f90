! A quadratic flux on a linear mesh gives a resolution-dependent field error.
PROGRAM test_field_repair
  USE globals, ONLY: phys, simpar, Mesh, refElPol, adapt, geom
  USE reference_element, ONLY: create_reference_element
  USE magnetic_geometry_state, ONLY: equilibrium => magnetic_equilibrium, poloidal_field_fit
  USE adaptivity_field, ONLY: retain_repair_field, candidate_field_error
  USE field_repair
  USE field_repair_mesh
  USE startup_field_repair, ONLY: prepare_startup_mesh
  USE field_repair_motion, ONLY: widen_patch
  USE solver_status
  IMPLICIT NONE
  TYPE(triangle_basis) :: basis

  CALL initialize_test_equilibrium()
  Mesh%elemType = 0
  CALL create_reference_element(refElPol,2,1,0)
  CALL init_basis(basis,1)
  CALL write_square_mesh()
  CALL check_rejection_at_cell_limit()
  CALL check_refined_square()
  CALL check_corner_motion()
  CALL check_startup_policy()
  WRITE(*,*) 'FIELD_REPAIR_PASS'
CONTAINS
  SUBROUTINE initialize_test_equilibrium()
    INTEGER, PARAMETER :: grid_size = 8
    REAL*8 :: radius(grid_size), height(grid_size), flux(grid_size,grid_size)
    REAL*8, ALLOCATABLE :: toroidal(:,:), toroidal_r(:,:), toroidal_z(:,:), toroidal_rz(:,:)
    INTEGER :: index, status
    CHARACTER(160) :: message

    radius = [(1.25d0+.4d0*index,index=1,grid_size)]
    height = [(-1.25d0+.4d0*index,index=1,grid_size)]
    DO index = 1,grid_size
       flux(:,index) = .6d0*(radius(index)-1.5d0)**2 + .1d0*height
    ENDDO
    CALL equilibrium%init(radius,height,flux,status,message)
    IF (status /= 0) ERROR STOP 'synthetic equilibrium initialization'
    phys%lscale = 1
    simpar%refval_length = 1
    poloidal_field_fit%applied_alpha = 1
    ALLOCATE(toroidal(grid_size,grid_size),source=2.d0)
    ALLOCATE(toroidal_r(grid_size,grid_size),toroidal_z(grid_size,grid_size),toroidal_rz(grid_size,grid_size),source=0.d0)
    CALL retain_repair_field(toroidal,toroidal_r,toroidal_z,toroidal_rz)
  END SUBROUTINE

  SUBROUTINE write_square_mesh()
    INTEGER :: unit
    OPEN(NEWUNIT=unit,FILE='square.msh',STATUS='new')
    WRITE(unit,'(A)') '$MeshFormat','2.2 0 8','$EndMeshFormat','$Nodes','4','1 2 0 0','2 3 0 0','3 3 1 0','4 2 1 0', &
         '$EndNodes','$Elements','6','1 1 2 1 11 1 2','2 1 2 2 12 2 3','3 1 2 3 13 3 4','4 1 2 5 14 4 1', &
         '5 2 2 4 15 1 2 3','6 2 2 4 15 1 3 4','$EndElements'
    CLOSE(unit)
  END SUBROUTINE

  SUBROUTINE check_rejection_at_cell_limit()
    TYPE(solver_status_t) :: status
    TYPE(candidate_mesh) :: retained
    INTEGER :: io_status
    CALL check_adaptive_field('square.msh',1,2,1,1.d-5,2,status)
    IF (status%backend_code /= field_repair_exhausted .OR. status%outcome /= solve_retry) ERROR STOP 'expected cell cap rejection'
    CALL read_candidate('square.msh',basis,2,1,retained,io_status)
    IF (io_status /= 0) ERROR STOP 'could not reload the rejected mesh'
    IF (SIZE(retained%vertex,2) /= 2) ERROR STOP 'rejection replaced mesh'
  END SUBROUTINE

  SUBROUTINE check_refined_square()
    TYPE(solver_status_t) :: status
    TYPE(candidate_mesh) :: refined
    INTEGER :: io_status, cell
    REAL*8 :: relative_error
    LOGICAL :: possible
    ! The field near R=2 requires the extended bisection budget.
    CALL check_adaptive_field('square.msh',1,2,1,1.d-5,512,status)
    IF (status%outcome /= solve_success) ERROR STOP 'field repair failed'
    CALL read_candidate('square.msh',basis,2,1,refined,io_status)
    IF (io_status /= 0) ERROR STOP 'could not reload repaired mesh'
    IF (SIZE(refined%vertex,2) <= 2) ERROR STOP 'repaired mesh missing'
    DO cell = 1,SIZE(refined%vertex,2)
       relative_error = candidate_field_error(refined%xy(:,:,cell),possible)
       IF (.NOT.possible .OR. relative_error < 0 .OR. relative_error > .05d0) ERROR STOP 'installed child field failed'
       IF (ANY(refined%tags(:,cell) /= [4,15])) ERROR STOP 'surface tags changed'
    ENDDO
    CALL check_connectivity_and_boundary_tags(refined)
  END SUBROUTINE

  SUBROUTINE check_connectivity_and_boundary_tags(refined)
    TYPE(candidate_mesh), INTENT(IN) :: refined
    TYPE(edge_table) :: edges
    INTEGER, ALLOCATABLE :: incidences(:)
    INTEGER :: cell, segment, edge, side, count_wall
    CALL build_edges(refined,edges)
    ALLOCATE(incidences(edges%count),source=0)
    DO cell = 1,SIZE(refined%vertex,2)
       incidences(edges%cell(:,cell)) = incidences(edges%cell(:,cell))+1
    ENDDO
    DO segment = 1,SIZE(refined%wall,2)
       edge = edges%lookup(refined%wall(1,segment),refined%wall(2,segment))
       IF (edge == 0) ERROR STOP 'unmatched boundary'
       IF (incidences(edge) /= 1) ERROR STOP 'boundary multiplicity'
       incidences(edge) = 2
    ENDDO
    IF (ANY(incidences /= 2)) ERROR STOP 'nonconforming interior edge'
    DO side = 1,4
       count_wall = COUNT(refined%wall(4,:) == 10+side .AND. refined%wall(3,:) == MERGE(side,5,side<4))
       IF (count_wall == 0 .OR. count_wall /= COUNT(refined%wall(4,:) == 10+side)) ERROR STOP 'boundary tags changed'
    ENDDO
  END SUBROUTINE

  SUBROUTINE check_startup_policy()
    REAL*8 :: coordinates(4,2)
    INTEGER, PARAMETER :: cells(2,3) = RESHAPE([1,1,2,3,3,4],[2,3])
    INTEGER, PARAMETER :: walls(4,2) = RESHAPE([1,2,3,4,2,3,4,1],[4,2])
    INTEGER, PARAMETER :: flags(4) = [9,9,9,9]
    INTEGER :: unit
    TYPE(native_mesh_data) :: output, second
    TYPE(solver_status_t) :: status

    coordinates(:,1) = [2.d0,3.d0,3.d0,2.d0]
    coordinates(:,2) = [0.d0,0.d0,1.d0,1.d0]
    geom%R0 = 0.d0
    adapt%geometry_path = ''
    CALL prepare_startup_mesh(coordinates,cells,walls,flags,output,status)
    IF (status%outcome /= solve_success .OR. ALLOCATED(output%xy)) ERROR STOP 'default modified the startup mesh'
    adapt%repair_initial_mesh = .TRUE.
    CALL prepare_startup_mesh(coordinates,cells,walls,flags,output,status)
    IF (status%outcome /= solve_fatal .OR. ALLOCATED(output%xy)) ERROR STOP 'missing startup CAD accepted'

    OPEN(NEWUNIT=unit,FILE='square.geo',STATUS='new')
    WRITE(unit,'(A)') 'Point(1)={2,0,0}; Point(2)={3,0,0}; Point(3)={3,1,0}; Point(4)={2,1,0};', &
         'Line(1)={1,2}; Line(2)={2,3}; Line(3)={3,4}; Line(4)={4,1};', &
         'Curve Loop(1)={1,2,3,4}; Plane Surface(1)={1}; Physical Curve(2)={1,2,3,4}; Physical Surface(4)={1};'
    CLOSE(unit)
    adapt%geometry_path = 'square.geo'
    adapt%max_elements = 512
    CALL prepare_startup_mesh(coordinates,cells,walls,flags,output,status)
    IF (status%outcome /= solve_success .OR. .NOT.ALLOCATED(output%xy)) ERROR STOP 'startup mesh repair failed'
    IF (SIZE(output%cells,1) <= 2 .OR. ANY(output%flags /= 9)) ERROR STOP 'startup connectivity or wall flags lost'
    CALL prepare_startup_mesh(output%xy,output%cells,output%boundaries,output%flags,second,status)
    IF (status%outcome /= solve_success .OR. ALLOCATED(second%xy)) ERROR STOP 'passing startup mesh modified'

    coordinates(:,2) = coordinates(:,2)+.1d0
    CALL prepare_startup_mesh(coordinates,cells,walls,flags,second,status)
    IF (status%outcome /= solve_fatal .OR. ALLOCATED(second%xy)) ERROR STOP 'mismatched startup CAD accepted'
    OPEN(NEWUNIT=unit,FILE='square.geo',STATUS='old')
    CLOSE(unit,STATUS='delete')
  END SUBROUTINE

  SUBROUTINE check_corner_motion()
    TYPE(candidate_mesh) :: patch
    REAL*8 :: corners(5,2)
    INTEGER :: face, corner, node
    LOGICAL :: feasible
    corners(:,1) = [2.d0,3.d0,3.d0,2.d0,2.5d0]
    corners(:,2) = [0.d0,0.d0,1.d0,1.d0,.02d0]
    ALLOCATE(patch%vertex(3,4),patch%xy(3,2,4),patch%changed(4),patch%error(4))
    DO face = 1,4
       patch%vertex(:,face) = [face,MOD(face,4)+1,5]
       patch%xy(:,:,face) = corners(patch%vertex(:,face),:)
    ENDDO
    CALL widen_patch(patch,basis,[1,2,3,4],[.TRUE.,.FALSE.,.FALSE.,.FALSE.],[5],1,.08d0,feasible)
    IF (.NOT.feasible) ERROR STOP 'feasible interior vertex move rejected'
    corners(5,2) = .08d0
    DO face = 1,4
       DO corner = 1,3
          node = patch%vertex(corner,face)
          IF (NORM2(patch%xy(corner,:,face)-corners(node,:)) > 1.d-10) ERROR STOP 'unexpected patch motion'
       ENDDO
    ENDDO
  END SUBROUTINE
END PROGRAM

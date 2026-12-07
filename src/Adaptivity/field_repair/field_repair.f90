MODULE field_repair
  USE globals, ONLY: geom, refElPol
  USE solver_status, ONLY: solver_status_t, solve_retry, solve_success
  USE adaptivity_field, ONLY: candidate_field_error, repair_field_available
  USE field_repair_mesh
  USE field_repair_motion, ONLY: widen_patch
  IMPLICIT NONE
  PRIVATE
  PUBLIC :: check_adaptive_field, repair_initial_field, check_initial_field, field_repair_exhausted

  INTEGER, PARAMETER :: field_repair_exhausted = -501
  INTEGER, PARAMETER :: max_openings = 6, bisection_budgets(2) = [6, 10]
  REAL*8, PARAMETER, PUBLIC :: field_tolerance = .05d0

  ! Shared by all patches on one candidate. Lengths are in metres.
  TYPE mesh_repair_context
     TYPE(triangle_basis) :: basis
     REAL*8 :: radial_shift, minimum_altitude
     LOGICAL :: allow_fixed_vertex_trial = .FALSE.
     INTEGER :: cell_limit
  END TYPE

  TYPE repair_patch
     INTEGER, ALLOCATABLE :: movable_vertices(:), incident_cells(:)
     INTEGER :: worst_cell
     REAL*8 :: initial_height
  END TYPE

  TYPE field_check_summary
     INTEGER :: impossible = 0, invalid = 0
     REAL*8 :: max_relative = 0.d0
  END TYPE
CONTAINS
  ! The file belongs to the candidate. Replace it only after every patch passes.
  SUBROUTINE check_adaptive_field(path,order,tri_type,line_type,hmin,limit,status)
    CHARACTER(*), INTENT(IN) :: path
    INTEGER, INTENT(IN) :: order, tri_type, line_type, limit
    REAL*8, INTENT(IN) :: hmin
    TYPE(solver_status_t), INTENT(OUT) :: status
    TYPE(candidate_mesh) :: mesh
    TYPE(mesh_repair_context) :: context
    TYPE(field_check_summary) :: summary
    REAL*8 :: started, checked
    INTEGER :: io_status

    CALL cpu_time(started)
    status = solver_status_t()
    IF (.NOT.repair_field_available() .OR. refElPol%Ndeg /= order) THEN
       status = solver_status_t(solve_retry,0,'Adaptive magnetic check lacks the equilibrium or reference element')
       RETURN
    ENDIF
    context%minimum_altitude = hmin
    context%cell_limit = limit
    CALL init_basis(context%basis,order)
    CALL read_candidate(path,context%basis,tri_type,line_type,mesh,io_status)
    IF (io_status /= 0) THEN
       status = solver_status_t(solve_retry,io_status,'Could not read the generated mesh for the magnetic field check')
       RETURN
    ENDIF

    context%radial_shift = MERGE(geom%R0,0.d0,MINVAL(mesh%xy(:,1,:)) < 1.d-6)
    mesh%error = -1
    CALL evaluate_pending_cells(mesh,context,summary)
    CALL report_check('Adaptive',mesh%error,summary,started)
    IF (ALL(mesh%error <= field_tolerance)) RETURN
    CALL repair_failing_cells(mesh,context,status)
    IF (status%outcome /= solve_success) RETURN
    CALL write_candidate(path,context%basis,mesh,io_status)
    IF (io_status /= 0) THEN
       status = solver_status_t(solve_retry,io_status,'Could not save the repaired magnetic mesh')
       RETURN
    ENDIF
    CALL cpu_time(checked)
    WRITE(*,'(A,ES11.4,A,F8.2)') 'Repaired mesh: maximum relative poloidal field error=',MAXVAL(mesh%error), &
         ', CPU seconds=',checked-started
  END SUBROUTINE

  ! Audit the actual incoming Fekete nodes before allocating a repair candidate.
  SUBROUTINE check_initial_field(x,cells,errors,unsafe)
    REAL*8, INTENT(IN) :: x(:,:)
    INTEGER, INTENT(IN) :: cells(:,:)
    REAL*8, ALLOCATABLE, INTENT(OUT) :: errors(:)
    LOGICAL, INTENT(OUT) :: unsafe
    TYPE(field_check_summary) :: summary
    REAL*8 :: started
    INTEGER :: cell
    CALL cpu_time(started)
    ALLOCATE(errors(SIZE(cells,1)))
    DO cell = 1,SIZE(cells,1)
       errors(cell) = cell_score(x(cells(cell,:),:),summary)
    ENDDO
    unsafe = summary%impossible + summary%invalid > 0
    CALL report_check('Startup',errors,summary,started)
  END SUBROUTINE

  ! The startup mesh already contains solver nodes in physical R,Z.
  SUBROUTINE repair_initial_field(x,cells,boundaries,flags,errors,hmin,limit,repaired,status)
    REAL*8, INTENT(IN) :: x(:,:), errors(:), hmin
    INTEGER, INTENT(IN) :: cells(:,:), boundaries(:,:), flags(:), limit
    TYPE(candidate_mesh), INTENT(OUT) :: repaired
    TYPE(solver_status_t), INTENT(OUT) :: status
    TYPE(mesh_repair_context) :: context
    INTEGER :: cell

    status = solver_status_t()
    IF (.NOT.repair_field_available() .OR. refElPol%elemType /= 0) THEN
       status = solver_status_t(solve_retry,0,'Startup magnetic repair requires a grid equilibrium and triangular mesh')
       RETURN
    ENDIF
    context%minimum_altitude = hmin
    context%cell_limit = limit
    context%allow_fixed_vertex_trial = .TRUE.
    context%radial_shift = 0.d0
    CALL init_basis(context%basis,refElPol%nDeg,solver_nodes=.TRUE.)
    repaired%vertex = TRANSPOSE(cells(:,1:3))
    ALLOCATE(repaired%xy(SIZE(cells,2),2,SIZE(cells,1)),repaired%error(SIZE(cells,1)),repaired%changed(SIZE(cells,1)))
    DO cell = 1,SIZE(cells,1)
       repaired%xy(:,:,cell) = x(cells(cell,:),:)
    ENDDO
    ALLOCATE(repaired%tags(2,SIZE(cells,1)),source=0)
    repaired%tags(1,:) = [(cell,cell=1,SIZE(cells,1))] ! Retain each child's checkpoint parent.
    ALLOCATE(repaired%wall(4,SIZE(flags)),source=0)
    repaired%wall(1,:) = boundaries(:,1)
    repaired%wall(2,:) = boundaries(:,SIZE(boundaries,2))
    repaired%wall(3,:) = flags
    repaired%changed = .FALSE.
    repaired%error = errors
    CALL repair_failing_cells(repaired,context,status)
  END SUBROUTINE

  SUBROUTINE report_check(label,errors,summary,started)
    CHARACTER(*), INTENT(IN) :: label
    REAL*8, INTENT(IN) :: errors(:),started
    TYPE(field_check_summary), INTENT(IN) :: summary
    REAL*8 :: finished
    CALL cpu_time(finished)
    WRITE(*,'(A,I0,A,I0,A,ES11.4,A,I0,A,I0,A,F8.2)') TRIM(label)//' magnetic check: cells=',SIZE(errors), &
         ', failed=',COUNT(errors > field_tolerance),', worst relative poloidal field error=',summary%max_relative, &
         ', Bpol above Btotal=',summary%impossible,', invalid samples or maps=',summary%invalid,', CPU seconds=',finished-started
  END SUBROUTINE

  SUBROUTINE repair_failing_cells(mesh,context,status)
    TYPE(candidate_mesh), INTENT(INOUT) :: mesh
    TYPE(mesh_repair_context), INTENT(IN) :: context
    TYPE(solver_status_t), INTENT(OUT) :: status
    status = solver_status_t()
    DO WHILE (ANY(mesh%error > field_tolerance))
       CALL repair_worst_patch(mesh,context,status)
       IF (status%outcome /= solve_success) RETURN
    ENDDO
  END SUBROUTINE

  SUBROUTINE repair_worst_patch(mesh,context,status)
    TYPE(candidate_mesh), INTENT(INOUT) :: mesh
    TYPE(mesh_repair_context), INTENT(IN) :: context
    TYPE(solver_status_t), INTENT(OUT) :: status
    TYPE(repair_patch) :: patch
    TYPE(candidate_mesh) :: trial
    LOGICAL, ALLOCATABLE :: failing(:)
    INTEGER :: pass, opening, openings, rounds, worst
    REAL*8 :: min_height
    LOGICAL :: accepted

    status = solver_status_t()
    failing = mesh%error > field_tolerance
    worst = MAXLOC(mesh%error,DIM=1)
    CALL select_patch(mesh,failing,context%minimum_altitude,worst,patch)
    openings = MERGE(max_openings,1,SIZE(patch%movable_vertices)>0)
    ! All openings get the cheaper bisection budget before any gets the larger one.
    DO pass = 1,SIZE(bisection_budgets)
       DO opening = 1,openings
          trial = mesh
          CALL try_opening(trial,context,patch,failing,patch%initial_height*2**opening, &
               bisection_budgets(pass),rounds,min_height,accepted)
          IF (.NOT.accepted) CYCLE
          WRITE(*,'(A,I0,A,I0,A,I0,A,ES11.4)') 'Adaptive magnetic repair: opening=',opening, &
               ', bisection rounds=',rounds,', added cells=',SIZE(trial%error)-SIZE(mesh%error), &
               ', min patch altitude [m]=',min_height
          CALL move_mesh(trial,mesh)
          RETURN
       ENDDO
    ENDDO
    ! On an incoming mesh, a regular cell can underresolve the equilibrium.
    ! Widening such a cell may be impossible even though bisection suffices.
    IF (context%allow_fixed_vertex_trial .AND. SIZE(patch%movable_vertices)>0) THEN
       trial = mesh
       DEALLOCATE(patch%movable_vertices)
       ALLOCATE(patch%movable_vertices(0))
       CALL try_opening(trial,context,patch,failing,patch%initial_height,MAXVAL(bisection_budgets),rounds,min_height,accepted)
       IF (accepted) THEN
          WRITE(*,'(A,I0,A,I0)') 'Startup magnetic repair with fixed vertices: bisection rounds=',rounds, &
               ', added cells=',SIZE(trial%error)-SIZE(mesh%error)
          CALL move_mesh(trial,mesh)
          RETURN
       ENDIF
    ENDIF
    status = solver_status_t(solve_retry,field_repair_exhausted,'')
    WRITE(status%message,'(A,I0,A,ES11.4,A,2ES13.5)') 'Adaptive magnetic repair exhausted: cell ',worst, &
         ', score ',mesh%error(worst),', corner R,Z [m] ',mesh%xy(1,:,worst)+[context%radial_shift,0.d0]
  END SUBROUTINE

  SUBROUTINE try_opening(trial,context,patch,failing,target_height,budget,rounds,min_height,accepted)
    TYPE(candidate_mesh), INTENT(INOUT) :: trial
    TYPE(mesh_repair_context), INTENT(IN) :: context
    TYPE(repair_patch), INTENT(IN) :: patch
    LOGICAL, INTENT(IN) :: failing(:)
    REAL*8, INTENT(IN) :: target_height
    INTEGER, INTENT(IN) :: budget
    INTEGER, INTENT(OUT) :: rounds
    REAL*8, INTENT(OUT) :: min_height
    LOGICAL, INTENT(OUT) :: accepted
    TYPE(candidate_mesh) :: children
    LOGICAL, ALLOCATABLE :: needs_split(:)
    LOGICAL :: feasible

    accepted = .FALSE.
    trial%changed = .FALSE.
    trial%changed(patch%incident_cells) = .TRUE.
    CALL widen_patch(trial,context%basis,patch%incident_cells,failing,patch%movable_vertices, &
         patch%worst_cell,target_height,feasible)
    IF (.NOT.feasible) RETURN
    DO rounds = 0,budget
       CALL evaluate_pending_cells(trial,context)
       needs_split = trial%changed .AND. trial%error > field_tolerance
       IF (.NOT.ANY(needs_split)) THEN
          accepted = patch_geometry_passes(trial,context,min_height)
          RETURN
       ENDIF
       IF (rounds == budget) RETURN
       CALL subdivide(trial,context%basis,needs_split,context%cell_limit,children,feasible)
       IF (.NOT.feasible) RETURN
       CALL move_mesh(children,trial)
    ENDDO
  END SUBROUTINE

  LOGICAL FUNCTION patch_geometry_passes(mesh,context,min_height) RESULT(passes)
    TYPE(candidate_mesh), INTENT(IN) :: mesh
    TYPE(mesh_repair_context), INTENT(IN) :: context
    REAL*8, INTENT(OUT) :: min_height
    INTEGER :: cell
    passes = .FALSE.
    min_height = HUGE(1.d0)
    DO cell = 1,SIZE(mesh%changed)
       IF (.NOT.mesh%changed(cell)) CYCLE
       min_height = MIN(min_height,corner_altitude(mesh%xy(:,:,cell)))
       IF (min_height < context%minimum_altitude) RETURN
       IF (.NOT.certified(context%basis,mesh%xy(:,:,cell),0)) RETURN
    ENDDO
    passes = .TRUE.
  END FUNCTION

  SUBROUTINE evaluate_pending_cells(mesh,context,summary)
    TYPE(candidate_mesh), INTENT(INOUT) :: mesh
    TYPE(mesh_repair_context), INTENT(IN) :: context
    TYPE(field_check_summary), OPTIONAL, INTENT(OUT) :: summary
    REAL*8 :: nodes(SIZE(context%basis%bary,1),2)
    INTEGER :: cell

    DO cell = 1,SIZE(mesh%error)
       IF (mesh%error(cell) >= 0) CYCLE
       nodes = map_nodes(context%basis%to_solver,mesh%xy(:,:,cell))
       nodes(:,1) = nodes(:,1) + context%radial_shift
       mesh%error(cell) = cell_score(nodes,summary)
    ENDDO
  END SUBROUTINE

  REAL*8 FUNCTION cell_score(nodes,summary) RESULT(error)
    REAL*8, INTENT(IN) :: nodes(:,:)
    TYPE(field_check_summary), OPTIONAL, INTENT(INOUT) :: summary
    LOGICAL :: possible
    error = candidate_field_error(nodes,possible)
    IF (PRESENT(summary)) THEN
       summary%max_relative = MAX(summary%max_relative,error)
       IF (.NOT.possible) summary%impossible = summary%impossible + 1
       IF (error < 0) summary%invalid = summary%invalid + 1
    ENDIF
    IF (error < 0) error = HUGE(1.d0)
    IF (.NOT.possible) error = MAX(1.d0,error)
  END FUNCTION

  SUBROUTINE select_patch(mesh,failing,hmin,seed,patch)
    TYPE(candidate_mesh), INTENT(IN) :: mesh
    LOGICAL, INTENT(IN) :: failing(:)
    REAL*8, INTENT(IN) :: hmin
    INTEGER, INTENT(IN) :: seed
    TYPE(repair_patch), INTENT(OUT) :: patch
    LOGICAL, ALLOCATABLE :: boundary(:), movable(:), shared(:)
    LOGICAL, ALLOCATABLE :: members(:), incident(:)
    INTEGER :: index, cell, previous_count

    ALLOCATE(boundary(MAXVAL(mesh%vertex)),members(SIZE(failing)))
    boundary = .FALSE.
    DO index = 1,SIZE(mesh%wall,2)
       boundary(mesh%wall(:2,index)) = .TRUE.
    ENDDO
    members = .FALSE.
    members(seed) = .TRUE.
    ! Grow until moving these corners cannot change a different failing patch.
    DO
       movable = vertices_of_cells(mesh,members) .AND. .NOT.boundary
       incident = members .OR. cells_touching_vertices(mesh,movable)
       shared = vertices_of_cells(mesh,incident) .AND. .NOT.boundary
       previous_count = COUNT(members)
       members = members .OR. (failing .AND. cells_touching_vertices(mesh,shared))
       IF (COUNT(members) == previous_count) EXIT
    ENDDO
    patch%worst_cell = seed
    patch%movable_vertices = PACK([(index,index=1,SIZE(movable))],movable)
    patch%incident_cells = PACK([(cell,cell=1,SIZE(incident))],incident)
    patch%initial_height = hmin
    DO cell = 1,SIZE(members)
       IF (members(cell)) patch%initial_height = MAX(patch%initial_height,corner_altitude(mesh%xy(:,:,cell)))
    ENDDO
  END SUBROUTINE

  FUNCTION vertices_of_cells(mesh,selected) RESULT(vertices)
    TYPE(candidate_mesh), INTENT(IN) :: mesh
    LOGICAL, INTENT(IN) :: selected(:)
    LOGICAL, ALLOCATABLE :: vertices(:)
    INTEGER :: cell
    ALLOCATE(vertices(MAXVAL(mesh%vertex)))
    vertices = .FALSE.
    DO cell = 1,SIZE(selected)
       IF (selected(cell)) vertices(mesh%vertex(:,cell)) = .TRUE.
    ENDDO
  END FUNCTION

  FUNCTION cells_touching_vertices(mesh,vertices) RESULT(touching)
    TYPE(candidate_mesh), INTENT(IN) :: mesh
    LOGICAL, INTENT(IN) :: vertices(:)
    LOGICAL, ALLOCATABLE :: touching(:)
    INTEGER :: cell
    ALLOCATE(touching(SIZE(mesh%vertex,2)))
    DO cell = 1,SIZE(touching)
       touching(cell) = ANY(vertices(mesh%vertex(:,cell)))
    ENDDO
  END FUNCTION

  PURE REAL*8 FUNCTION corner_altitude(points)
    REAL*8, INTENT(IN) :: points(:,:)
    corner_altitude = ABS(cross(points(2,:)-points(1,:),points(3,:)-points(1,:)))/MAXVAL(edge_lengths(points))
  END FUNCTION
END MODULE

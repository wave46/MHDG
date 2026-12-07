! Check the complete incoming mesh once, before assembly or solution transfer.
MODULE startup_field_repair
  USE globals, ONLY: adapt, geom, refElPol
  USE gmsh, ONLY: gmsh_t
  USE solver_status, ONLY: solver_status_t, solve_success, solve_fatal
  USE field_repair, ONLY: check_initial_field, repair_initial_field, field_tolerance
  USE field_repair_mesh, ONLY: candidate_mesh, native_mesh_data, export_native_mesh
  IMPLICIT NONE
  PRIVATE
  PUBLIC :: prepare_startup_mesh, native_mesh_data
CONTAINS
  SUBROUTINE prepare_startup_mesh(x,cells,boundaries,flags,output,status)
    REAL*8, INTENT(IN) :: x(:,:) ! physical coordinates (m), in solver node order
    INTEGER, INTENT(IN) :: cells(:,:), boundaries(:,:), flags(:)
    TYPE(native_mesh_data), INTENT(OUT) :: output
    TYPE(solver_status_t), INTENT(OUT) :: status
    TYPE(candidate_mesh) :: repaired
    REAL*8, ALLOCATABLE :: errors(:)
    LOGICAL :: unsafe
    INTEGER :: worst

    status = solver_status_t()
    CALL check_initial_field(x,cells,errors,unsafe)
    IF (ALL(errors <= field_tolerance)) RETURN
    worst = MAXLOC(errors,DIM=1)
    WRITE(*,'(A,I0,A,2ES14.6)') 'Startup magnetic check failed at cell ',worst,', corner R,Z [m] ',x(cells(worst,1),:)
    IF (.NOT.adapt%repair_initial_mesh) THEN
       WRITE(*,'(A)') 'To repair this mesh, set repair_initial_mesh = .true. in ADAPT_LST and supply the matching geometry_path.'
       IF (unsafe) status = solver_status_t(solve_fatal,0,'Invalid startup field or mapping; assembly cannot proceed')
       RETURN
    ENDIF
    IF (refElPol%elemType /= 0) THEN
       status = solver_status_t(solve_fatal,0,'Startup magnetic repair requires triangular elements')
       RETURN
    ENDIF
    CALL verify_boundary_geometry(x,boundaries,flags,status)
    IF (status%outcome /= solve_success) RETURN
    CALL repair_initial_field(x,cells,boundaries,flags,errors,adapt%mesh_size_min,adapt%max_elements,repaired,status)
    IF (status%outcome /= solve_success) RETURN
    CALL export_native_mesh(repaired,refElPol%nDeg,output)
    ! Recheck the coordinates actually retained after adjacent cells share nodes.
    CALL check_initial_field(output%xy,output%cells,errors,unsafe)
    IF (ANY(errors > field_tolerance)) status = solver_status_t(solve_fatal,0,'Assembled startup mesh failed the magnetic check')
  END SUBROUTINE

  SUBROUTINE verify_boundary_geometry(x,boundaries,flags,status)
    REAL*8, INTENT(IN) :: x(:,:)
    INTEGER, INTENT(IN) :: boundaries(:,:),flags(:)
    TYPE(solver_status_t), INTENT(OUT) :: status
    TYPE(gmsh_t) :: gm
    REAL*8 :: tolerance
    INTEGER :: ierr
    LOGICAL :: exists, matches

    status = solver_status_t(solve_fatal,0,'Startup repair requires a readable matching .geo file in geometry_path')
    INQUIRE(FILE=TRIM(adapt%geometry_path),EXIST=exists)
    IF (LEN_TRIM(adapt%geometry_path)==0 .OR. .NOT.exists) RETURN
    CALL gm%initialize(readConfigFiles=.FALSE.,ierr=ierr)
    IF (ierr /= 0) RETURN
    CALL gm%open(TRIM(adapt%geometry_path),ierr=ierr)
    IF (ierr == 0) THEN
       CALL gm%option%getNumber('Geometry.Tolerance',tolerance)
       ! CAD can be specified in either physical R or the local R-R0 frame.
       matches = boundaries_match(gm,x,boundaries,flags,0.d0,tolerance)
       IF (.NOT.matches .AND. geom%R0 /= 0.d0) matches = boundaries_match(gm,x,boundaries,flags,geom%R0,tolerance)
       IF (matches) THEN
          status = solver_status_t()
       ELSE
          status%message = 'Startup mesh boundary corners or physical groups disagree with geometry_path'
       ENDIF
    ENDIF
    CALL gm%finalize()
  END SUBROUTINE

  LOGICAL FUNCTION boundaries_match(gm,x,boundaries,flags,shift,tolerance) RESULT(matches)
    TYPE(gmsh_t), INTENT(IN) :: gm
    REAL*8, INTENT(IN) :: x(:,:),shift,tolerance
    INTEGER, INTENT(IN) :: boundaries(:,:), flags(:)
    ! MHDG boundary flags for the Gmsh physical curves IN, OUT, LIM, PUMP and PUFF.
    INTEGER, PARAMETER :: physical_group(9) = [0,0,0,0,5,6,3,1,2]
    INTEGER, ALLOCATABLE :: curves(:)
    INTEGER :: flag,segment,ierr
    matches = .FALSE.
    IF (ANY(flags < 1) .OR. ANY(flags > SIZE(physical_group))) RETURN
    DO flag = 1,SIZE(physical_group)
       IF (.NOT.ANY(flags == flag)) CYCLE
       IF (physical_group(flag) == 0) RETURN
       CALL gm%model%getEntitiesForPhysicalGroup(1,physical_group(flag),curves,ierr)
       IF (ierr /= 0) RETURN
       DO segment = 1,SIZE(flags)
          IF (flags(segment) /= flag) CYCLE
          IF (.NOT.edge_on_curve(gm,curves,x(boundaries(segment,[1,SIZE(boundaries,2)]),:),shift,tolerance)) RETURN
       ENDDO
    ENDDO
    matches = .TRUE.
  END FUNCTION

  LOGICAL FUNCTION edge_on_curve(gm,curves,ends,shift,tolerance) RESULT(matches)
    TYPE(gmsh_t), INTENT(IN) :: gm
    INTEGER, INTENT(IN) :: curves(:)
    REAL*8, INTENT(IN) :: ends(2,2),shift,tolerance
    REAL*8 :: points(3,2)
    REAL*8, ALLOCATABLE :: closest(:),parameters(:)
    INTEGER :: curve,ierr
    points = 0.d0
    points(1,:) = ends(:,1)-shift
    points(2,:) = ends(:,2)
    matches = .FALSE.
    DO curve = 1,SIZE(curves)
       CALL gm%model%getClosestPoint(1,curves(curve),RESHAPE(points,[6]),closest,parameters,ierr)
       IF (ierr /= 0 .OR. SIZE(closest) /= 6) CYCLE
       matches = ALL(NORM2(RESHAPE(closest,[3,2])-points,DIM=1) <= tolerance)
       IF (matches) RETURN
    ENDDO
  END FUNCTION
END MODULE

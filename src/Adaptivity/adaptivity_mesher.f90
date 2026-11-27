MODULE adaptivity_mesher_module
  USE iso_c_binding, ONLY: c_size_t
  USE ieee_arithmetic, ONLY: ieee_is_finite
  USE gmsh, ONLY: gmsh_t
  USE solver_status, ONLY: solver_status_t,solve_retry,solve_success
  IMPLICIT NONE
  PRIVATE
  PUBLIC :: generate_candidate
CONTAINS
  SUBROUTINE generate_candidate(gm,order,limit,aligned,max_repairs,status)
    TYPE(gmsh_t), INTENT(IN) :: gm
    INTEGER, INTENT(IN) :: order,limit,max_repairs
    LOGICAL, INTENT(IN) :: aligned
    TYPE(solver_status_t), INTENT(OUT) :: status
    INTEGER :: attempt
    INTEGER(c_size_t), ALLOCATABLE :: folded(:,:)

    status = solver_status_t()
    IF (aligned) CALL gm%option%setNumber('Mesh.ElementOrder',1.d0)
    DO attempt=0,max_repairs
       CALL gm%model%mesh%generate(2)
       CALL check_cell_limit(gm,limit,status)
       IF (status%outcome/=solve_success) RETURN
       CALL gm%model%mesh%setOrder(order)
       IF (.NOT.aligned .OR. order==1) THEN
          CALL gm%model%mesh%optimize('HighOrder')
          RETURN
       ENDIF

       ! Optimizing a folded high-order mesh can abort inside Gmsh.
       CALL folded_triangle_corners(gm,order,folded,status)
       IF (status%outcome/=solve_success) RETURN
       IF (SIZE(folded,2)==0) THEN
          CALL gm%model%mesh%optimize('HighOrder')
          CALL folded_triangle_corners(gm,order,folded,status)
          IF (status%outcome/=solve_success) RETURN
          IF (SIZE(folded,2)==0) RETURN
       ENDIF
       IF (attempt==max_repairs) EXIT
       CALL split_folded_boundary_curves(gm,order,folded,status)
       IF (status%outcome/=solve_success) RETURN
    END DO
    status%outcome = solve_retry
    WRITE(status%message,'(A,I0,A)') 'Curved triangles remain inverted after ',max_repairs,' boundary repairs'
  END SUBROUTINE generate_candidate

  SUBROUTINE check_cell_limit(gm,limit,status)
    TYPE(gmsh_t), INTENT(IN) :: gm
    INTEGER, INTENT(IN) :: limit
    TYPE(solver_status_t), INTENT(INOUT) :: status
    INTEGER, ALLOCATABLE :: types(:)
    INTEGER(c_size_t), ALLOCATABLE :: tags(:),nodes(:)
    INTEGER :: i,count
    IF (limit==0) RETURN
    CALL gm%model%mesh%getElementTypes(types,dim=2)
    count = 0
    DO i=1,SIZE(types)
       CALL gm%model%mesh%getElementsByType(types(i),tags,nodes)
       count = count+SIZE(tags)
    ENDDO
    IF (count<=limit) RETURN
    status%outcome = solve_retry
    WRITE(status%message,'(A,I0,A,I0)') 'Adaptive mesh exceeds max_elements: candidate=',count,', limit=',limit
  END SUBROUTINE check_cell_limit

  SUBROUTINE folded_triangle_corners(gm,order,corners,status)
    TYPE(gmsh_t), INTENT(IN) :: gm
    INTEGER, INTENT(IN) :: order
    INTEGER(c_size_t), ALLOCATABLE, INTENT(OUT) :: corners(:,:)
    TYPE(solver_status_t), INTENT(INOUT) :: status
    INTEGER(c_size_t), ALLOCATABLE :: tags(:),nodes(:)
    REAL*8, ALLOCATABLE :: quality(:)
    LOGICAL, ALLOCATABLE :: folded(:)
    INTEGER :: triangle_type,nodes_per_triangle,i

    triangle_type = gm%model%mesh%getElementType('Triangle',order)
    CALL gm%model%mesh%getElementsByType(triangle_type,tags,nodes)
    IF (SIZE(tags)==0) THEN
       status = solver_status_t(solve_retry,0,'BAMG candidate contains no triangles of the requested order')
       RETURN
    ENDIF
    CALL gm%model%mesh%getElementQualities(tags,quality,'minSJ')
    folded = .NOT.ieee_is_finite(quality) .OR. quality<=0.d0
    ALLOCATE(corners(3,COUNT(folded)))
    IF (SIZE(corners,2)==0) RETURN
    nodes_per_triangle = SIZE(nodes)/SIZE(tags)
    DO i=1,3
       corners(i,:) = PACK(nodes(i::nodes_per_triangle),folded)
    END DO
  END SUBROUTINE folded_triangle_corners

  SUBROUTINE split_folded_boundary_curves(gm,order,folded,status)
    TYPE(gmsh_t), INTENT(IN) :: gm
    INTEGER, INTENT(IN) :: order
    INTEGER(c_size_t), INTENT(IN) :: folded(:,:)
    TYPE(solver_status_t), INTENT(INOUT) :: status
    INTEGER, ALLOCATABLE :: surfaces(:,:),boundary(:,:),new_segments(:)
    INTEGER(c_size_t), ALLOCATABLE :: tags(:),nodes(:)
    INTEGER :: line_type,curve,edge

    CALL gm%model%getEntities(surfaces,2)
    CALL gm%model%getBoundary(surfaces,boundary,combined=.TRUE.,oriented=.FALSE.)
    ALLOCATE(new_segments(SIZE(boundary,2)),source=0)
    line_type = gm%model%mesh%getElementType('Line',order)
    DO curve=1,SIZE(new_segments)
       CALL gm%model%mesh%getElementsByType(line_type,tags,nodes,tag=boundary(2,curve))
       DO edge=1,SIZE(nodes),order+1
          IF (edge_on_folded_triangle(nodes(edge:edge+1),folded)) THEN
             new_segments(curve) = 2*SIZE(tags)
             EXIT
          ENDIF
       END DO
    END DO
    IF (ALL(new_segments==0)) THEN
       status = solver_status_t(solve_retry,0,'Inverted triangle has no repairable boundary edge')
       RETURN
    ENDIF

    CALL gm%model%mesh%clear()
    DO curve=1,SIZE(new_segments)
       ! Gmsh prescribes the number of points, including both endpoints.
       IF (new_segments(curve)>0) CALL gm%model%mesh%setTransfiniteCurve(boundary(2,curve),new_segments(curve)+1)
    END DO
  END SUBROUTINE split_folded_boundary_curves

  PURE LOGICAL FUNCTION edge_on_folded_triangle(edge,folded)
    INTEGER(c_size_t), INTENT(IN) :: edge(2),folded(:,:)
    INTEGER :: cell
    DO cell=1,SIZE(folded,2)
       IF (ANY(folded(:,cell)==edge(1)) .AND. ANY(folded(:,cell)==edge(2))) EXIT
    END DO
    edge_on_folded_triangle = cell<=SIZE(folded,2)
  END FUNCTION edge_on_folded_triangle

END MODULE adaptivity_mesher_module

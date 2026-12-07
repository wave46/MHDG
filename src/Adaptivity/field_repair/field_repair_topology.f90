MODULE field_repair_topology
  USE field_repair_geometry, ONLY: triangle_basis, edge_lengths, child_map, map_nodes
  IMPLICIT NONE
  PRIVATE
  PUBLIC :: candidate_mesh, edge_table, subdivide, move_mesh, find_edge, build_edges

  TYPE candidate_mesh
     REAL*8, ALLOCATABLE :: xy(:,:,:) ! local node, coordinate, triangle
     INTEGER, ALLOCATABLE :: vertex(:,:), tags(:,:), wall(:,:) ! Wall columns hold two endpoints, physical tag, entity tag.
     INTEGER :: triangle_type = 0, line_type = 0
     REAL*8, ALLOCATABLE :: error(:)
     LOGICAL, ALLOCATABLE :: changed(:)
  END TYPE

  TYPE edge_table
     INTEGER, ALLOCATABLE :: head(:), link(:), ends(:,:), cell(:,:)
     INTEGER :: count
   CONTAINS
     PROCEDURE :: lookup => find_edge
  END TYPE
CONTAINS
  ! Both incident triangles use the same midpoint ID. Subdivide tagged wall
  ! segments with that same ID so boundary connectivity follows the surface.
  SUBROUTINE subdivide(mesh,basis,failing,limit,refined,feasible)
    TYPE(candidate_mesh), INTENT(IN) :: mesh
    TYPE(triangle_basis), INTENT(IN) :: basis
    LOGICAL, INTENT(IN) :: failing(:)
    INTEGER, INTENT(IN) :: limit
    TYPE(candidate_mesh), INTENT(OUT) :: refined
    LOGICAL, INTENT(OUT) :: feasible
    TYPE(edge_table) :: edges
    INTEGER, ALLOCATABLE :: midpoints(:)
    INTEGER :: cell_count, wall_count, parent, emitted

    feasible = .FALSE.
    CALL build_edges(mesh,edges)
    CALL mark_longest_edges(mesh,edges,failing,midpoints,cell_count)
    IF (limit > 0 .AND. cell_count > limit) RETURN
    wall_count = refined_wall_count(mesh,edges,midpoints)
    IF (wall_count < 0) RETURN
    CALL allocate_refined_mesh(mesh,refined,cell_count,wall_count)
    emitted = 0
    DO parent = 1,SIZE(failing)
       CALL append_children(mesh,basis,parent,midpoints(edges%cell(:,parent)),refined,emitted)
    ENDDO
    CALL split_boundary_segments(mesh,edges,midpoints,refined%wall)
    feasible = .TRUE.
  END SUBROUTINE

  SUBROUTINE mark_longest_edges(mesh,edges,failing,midpoints,cell_count)
    TYPE(candidate_mesh), INTENT(IN) :: mesh
    TYPE(edge_table), INTENT(IN) :: edges
    LOGICAL, INTENT(IN) :: failing(:)
    INTEGER, ALLOCATABLE, INTENT(OUT) :: midpoints(:)
    INTEGER, INTENT(OUT) :: cell_count
    INTEGER :: cell, side, edge, last_node
    ALLOCATE(midpoints(edges%count),source=0)
    last_node = MAXVAL(mesh%vertex)
    DO cell = 1,SIZE(failing)
       IF (.NOT.failing(cell)) CYCLE
       side = MAXLOC(edge_lengths(mesh%xy(:,:,cell)),DIM=1)
       edge = edges%cell(side,cell)
       IF (midpoints(edge) /= 0) CYCLE
       last_node = last_node+1
       midpoints(edge) = last_node
    ENDDO
    cell_count = SIZE(failing)
    DO cell = 1,SIZE(failing)
       cell_count = cell_count + COUNT(midpoints(edges%cell(:,cell)) /= 0)
    ENDDO
  END SUBROUTINE

  INTEGER FUNCTION refined_wall_count(mesh,edges,midpoints) RESULT(wall_count)
    TYPE(candidate_mesh), INTENT(IN) :: mesh
    TYPE(edge_table), INTENT(IN) :: edges
    INTEGER, INTENT(IN) :: midpoints(:)
    INTEGER :: segment, edge
    wall_count = SIZE(mesh%wall,2)
    DO segment = 1,SIZE(mesh%wall,2)
       edge = edges%lookup(mesh%wall(1,segment),mesh%wall(2,segment))
       IF (edge == 0) THEN
          wall_count = -1
          RETURN
       ENDIF
       IF (midpoints(edge) /= 0) wall_count = wall_count+1
    ENDDO
  END FUNCTION

  SUBROUTINE allocate_refined_mesh(mesh,refined,cell_count,wall_count)
    TYPE(candidate_mesh), INTENT(IN) :: mesh
    TYPE(candidate_mesh), INTENT(OUT) :: refined
    INTEGER, INTENT(IN) :: cell_count, wall_count
    ALLOCATE(refined%xy(SIZE(mesh%xy,1),2,cell_count),refined%vertex(3,cell_count),refined%tags(2,cell_count), &
         refined%changed(cell_count),refined%error(cell_count),refined%wall(4,wall_count))
    refined%triangle_type = mesh%triangle_type
    refined%line_type = mesh%line_type
  END SUBROUTINE

  SUBROUTINE append_children(mesh,basis,parent,midpoints,refined,emitted)
    TYPE(candidate_mesh), INTENT(IN) :: mesh
    TYPE(triangle_basis), INTENT(IN) :: basis
    INTEGER, INTENT(IN) :: parent, midpoints(3)
    TYPE(candidate_mesh), INTENT(INOUT) :: refined
    INTEGER, INTENT(INOUT) :: emitted
    INTEGER :: nodes(6), children(3,4), child, split_count
    split_count = COUNT(midpoints /= 0)
    IF (split_count == 0) THEN
       emitted = emitted+1
       refined%xy(:,:,emitted) = mesh%xy(:,:,parent)
       refined%vertex(:,emitted) = mesh%vertex(:,parent)
       refined%tags(:,emitted) = mesh%tags(:,parent)
       refined%changed(emitted) = mesh%changed(parent)
       refined%error(emitted) = mesh%error(parent)
       RETURN
    ENDIF
    nodes = [mesh%vertex(:,parent),midpoints]
    CALL child_corner_indices(midpoints /= 0,children)
    DO child = 1,split_count+1
       emitted = emitted+1
       refined%xy(:,:,emitted) = map_nodes(child_map(basis,children(:,child)),mesh%xy(:,:,parent))
       refined%vertex(:,emitted) = nodes(children(:,child))
       refined%tags(:,emitted) = mesh%tags(:,parent)
       refined%changed(emitted) = .TRUE.
       refined%error(emitted) = -1
    ENDDO
  END SUBROUTINE

  PURE SUBROUTINE child_corner_indices(split,children)
    LOGICAL, INTENT(IN) :: split(3)
    INTEGER, INTENT(OUT) :: children(3,4)
    ! Bits 1,2,4 mark the three sides. Nodes 4,5,6 are their respective midpoints.
    ! Each triple lists a child's corners counterclockwise in the parent reference triangle.
    SELECT CASE(SUM(MERGE([1,2,4],0,split)))
    CASE(1)
       children(:,:2)=RESHAPE([4,3,1, 3,4,2],[3,2])
    CASE(2)
       children(:,:2)=RESHAPE([2,5,1, 5,3,1],[3,2])
    CASE(4)
       children(:,:2)=RESHAPE([2,6,1, 3,6,2],[3,2])
    CASE(3)
       children(:,:3)=RESHAPE([5,3,1, 4,5,1, 5,4,2],[3,3])
    CASE(5)
       children(:,:3)=RESHAPE([4,6,1, 6,4,2, 3,6,2],[3,3])
    CASE(6)
       children(:,:3)=RESHAPE([2,5,1, 5,6,1, 6,5,3],[3,3])
    CASE(7)
       children=RESHAPE([5,4,2, 6,5,3, 6,4,5, 4,6,1],[3,4])
    END SELECT
  END SUBROUTINE

  SUBROUTINE split_boundary_segments(mesh,edges,midpoints,wall)
    TYPE(candidate_mesh), INTENT(IN) :: mesh
    TYPE(edge_table), INTENT(IN) :: edges
    INTEGER, INTENT(IN) :: midpoints(:)
    INTEGER, INTENT(OUT) :: wall(:,:)
    INTEGER :: segment, midpoint, emitted
    emitted = 0
    DO segment = 1,SIZE(mesh%wall,2)
       midpoint = midpoints(edges%lookup(mesh%wall(1,segment),mesh%wall(2,segment)))
       emitted = emitted+1
       wall(:,emitted) = mesh%wall(:,segment)
       IF (midpoint == 0) CYCLE
       wall(2,emitted) = midpoint
       emitted = emitted+1
       wall(:,emitted) = [midpoint,mesh%wall(2:4,segment)]
    ENDDO
  END SUBROUTINE

  SUBROUTINE build_edges(mesh,edges)
    TYPE(candidate_mesh), INTENT(IN) :: mesh
    TYPE(edge_table), INTENT(OUT) :: edges
    INTEGER :: cell, side, edge, first, second, starts(3), ends(3), cells
    cells = SIZE(mesh%vertex,2)
    ALLOCATE(edges%cell(3,cells),edges%head(MAXVAL(mesh%vertex)),edges%link(3*cells),edges%ends(2,3*cells))
    edges%head = 0
    edges%count = 0
    DO cell = 1,cells
       starts = mesh%vertex(:,cell)
       ends = starts([2,3,1])
       DO side = 1,3
          first = MIN(starts(side),ends(side))
          second = MAX(starts(side),ends(side))
          edge = edges%lookup(first,second)
          IF (edge == 0) THEN
             edges%count = edges%count+1
             edge = edges%count
             edges%ends(:,edge) = [first,second]
             edges%link(edge) = edges%head(first)
             edges%head(first) = edge
          ENDIF
          edges%cell(side,cell) = edge
       ENDDO
    ENDDO
  END SUBROUTINE

  INTEGER FUNCTION find_edge(edges,first,second) RESULT(edge)
    CLASS(edge_table), INTENT(IN) :: edges
    INTEGER, INTENT(IN) :: first, second
    edge = edges%head(MIN(first,second))
    DO WHILE (edge /= 0)
       IF (edges%ends(2,edge) == MAX(first,second)) RETURN
       edge = edges%link(edge)
    ENDDO
  END FUNCTION

  SUBROUTINE move_mesh(source,dest)
    TYPE(candidate_mesh), INTENT(INOUT) :: source
    TYPE(candidate_mesh), INTENT(OUT) :: dest
    CALL MOVE_ALLOC(source%xy,dest%xy)
    CALL MOVE_ALLOC(source%vertex,dest%vertex)
    CALL MOVE_ALLOC(source%tags,dest%tags)
    CALL MOVE_ALLOC(source%wall,dest%wall)
    CALL MOVE_ALLOC(source%error,dest%error)
    CALL MOVE_ALLOC(source%changed,dest%changed)
    dest%triangle_type = source%triangle_type
    dest%line_type = source%line_type
  END SUBROUTINE
END MODULE

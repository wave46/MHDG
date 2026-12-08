! Read and write the MSH 2.2 ASCII candidate produced by the adaptive Gmsh session.
MODULE field_repair_mesh
  USE field_repair_geometry
  USE field_repair_topology
  IMPLICIT NONE
  PRIVATE
  PUBLIC :: candidate_mesh, triangle_basis, edge_table, read_candidate, write_candidate, &
       build_edges, subdivide, init_basis, map_nodes, move_mesh, certified, edge_lengths, cross, find_edge, determinant_coefficients

  PUBLIC :: native_mesh_data, export_native_mesh
  TYPE native_mesh_data
     REAL*8, ALLOCATABLE :: xy(:,:)
     INTEGER, ALLOCATABLE :: cells(:,:), boundaries(:,:), flags(:), parents(:)
  END TYPE

  TYPE msh_numbering
     REAL*8, ALLOCATABLE :: xy(:,:)
     INTEGER, ALLOCATABLE :: corners(:), edge_nodes(:,:), cells(:,:)
     INTEGER :: node_count = 0
  END TYPE
CONTAINS
  SUBROUTINE read_candidate(path,basis,tri_type,line_type,mesh,io_status)
    CHARACTER(*), INTENT(IN) :: path
    TYPE(triangle_basis), INTENT(IN) :: basis
    INTEGER, INTENT(IN) :: tri_type, line_type
    TYPE(candidate_mesh), INTENT(OUT) :: mesh
    INTEGER, INTENT(OUT) :: io_status
    REAL*8, ALLOCATABLE :: points(:,:)
    INTEGER :: unit

    OPEN(NEWUNIT=unit,FILE=path,STATUS='old',ACTION='read',IOSTAT=io_status)
    IF (io_status /= 0) RETURN
    CALL read_node_coordinates(unit,points,io_status)
    IF (io_status == 0) THEN
       mesh%triangle_type = tri_type
       mesh%line_type = line_type
       CALL read_elements(unit,SIZE(basis%bary,1),points,mesh,io_status)
    ENDIF
    CLOSE(unit)
  END SUBROUTINE

  SUBROUTINE read_node_coordinates(unit,points,io_status)
    INTEGER, INTENT(IN) :: unit
    REAL*8, ALLOCATABLE, INTENT(OUT) :: points(:,:)
    INTEGER, INTENT(OUT) :: io_status
    CHARACTER(4096) :: line
    REAL*8 :: unused_z
    INTEGER :: node_count, node, tag
    DO
       READ(unit,'(A)',IOSTAT=io_status) line
       IF (io_status /= 0) RETURN
       IF (line == '$Nodes') EXIT
    ENDDO
    READ(unit,*,IOSTAT=io_status) node_count
    IF (io_status /= 0) RETURN
    ALLOCATE(points(node_count,2))
    DO node = 1,node_count
       READ(unit,*,IOSTAT=io_status) tag,points(node,:),unused_z
       IF (io_status /= 0) RETURN
       IF (tag /= node) THEN
          io_status = 1
          RETURN
       ENDIF
    ENDDO
    READ(unit,'(A)',IOSTAT=io_status) line
  END SUBROUTINE

  SUBROUTINE read_elements(unit,nodes_per_cell,points,mesh,io_status)
    INTEGER, INTENT(IN) :: unit, nodes_per_cell
    REAL*8, INTENT(IN) :: points(:,:)
    TYPE(candidate_mesh), INTENT(INOUT) :: mesh
    INTEGER, INTENT(OUT) :: io_status
    INTEGER, ALLOCATABLE :: cells(:,:), tags(:,:), walls(:,:)
    INTEGER :: records, record, cell_count, wall_count, cell, kind, physical, entity, nodes(nodes_per_cell)
    CHARACTER(4096) :: line

    READ(unit,'(A)',IOSTAT=io_status) line
    IF (io_status /= 0) RETURN
    IF (line /= '$Elements') THEN
       io_status = 1
       RETURN
    ENDIF
    READ(unit,*,IOSTAT=io_status) records
    IF (io_status /= 0) RETURN
    ALLOCATE(cells(nodes_per_cell,records),tags(2,records),walls(4,records))
    cell_count = 0
    wall_count = 0
    DO record = 1,records
       READ(unit,'(A)',IOSTAT=io_status) line
       IF (io_status /= 0) RETURN
       CALL parse_element(line,mesh%triangle_type,mesh%line_type,SIZE(points,1),kind,physical,entity,nodes,io_status)
       IF (io_status /= 0) RETURN
       IF (kind == mesh%triangle_type) THEN
          cell_count = cell_count+1
          cells(:,cell_count) = nodes
          tags(:,cell_count) = [physical,entity]
       ELSE
          wall_count = wall_count+1
          walls(:,wall_count) = [nodes(:2),physical,entity]
       ENDIF
    ENDDO
    IF (cell_count == 0) THEN
       io_status = 1
       RETURN
    ENDIF
    mesh%vertex = cells(1:3,:cell_count)
    mesh%tags = tags(:,:cell_count)
    mesh%wall = walls(:,:wall_count)
    ALLOCATE(mesh%xy(nodes_per_cell,2,cell_count),mesh%error(cell_count),mesh%changed(cell_count))
    DO cell = 1,cell_count
       mesh%xy(:,:,cell) = points(cells(:,cell),:)
    ENDDO
    mesh%changed = .FALSE.
  END SUBROUTINE

  SUBROUTINE parse_element(line,triangle_type,line_type,node_count,kind,physical,entity,nodes,io_status)
    CHARACTER(*), INTENT(IN) :: line
    INTEGER, INTENT(IN) :: triangle_type, line_type, node_count
    INTEGER, INTENT(OUT) :: kind, physical, entity, nodes(:), io_status
    INTEGER :: tag, tag_count, needed
    READ(line,*,IOSTAT=io_status) tag,kind,tag_count,physical,entity
    IF (io_status /= 0) RETURN
    IF (tag_count /= 2 .OR. (kind /= triangle_type .AND. kind /= line_type)) THEN
       io_status = 1
       RETURN
    ENDIF
    needed = MERGE(SIZE(nodes),2,kind == triangle_type)
    READ(line,*,IOSTAT=io_status) tag,kind,tag_count,physical,entity,nodes(:needed)
    IF (io_status /= 0) RETURN
    IF (ANY(nodes(:needed) < 1) .OR. ANY(nodes(:needed) > node_count)) io_status = 1
  END SUBROUTINE

  SUBROUTINE write_candidate(path,basis,mesh,io_status)
    CHARACTER(*), INTENT(IN) :: path
    TYPE(triangle_basis), INTENT(IN) :: basis
    TYPE(candidate_mesh), INTENT(IN) :: mesh
    INTEGER, INTENT(OUT) :: io_status
    TYPE(edge_table) :: edges
    TYPE(msh_numbering) :: numbers
    INTEGER :: unit, close_status

    CALL build_edges(mesh,edges)
    CALL number_mesh_nodes(mesh,basis%p,edges,numbers)
    OPEN(NEWUNIT=unit,FILE=path//'.repaired',STATUS='replace',ACTION='write',IOSTAT=io_status)
    IF (io_status /= 0) RETURN
    CALL copy_msh_header(path,unit,io_status)
    IF (io_status == 0) CALL write_nodes(unit,numbers,io_status)
    IF (io_status == 0) CALL write_elements(unit,mesh,basis%p,edges,numbers,io_status)
    CLOSE(unit,IOSTAT=close_status)
    IF (io_status == 0) io_status = close_status
    IF (io_status == 0) CALL RENAME(path//'.repaired',path,io_status)
  END SUBROUTINE

  ! Both nodal layouts start with corners and oriented edge nodes.
  ! Interior nodes are private to each cell and retain their input ordering.
  SUBROUTINE export_native_mesh(mesh,degree,output)
    TYPE(candidate_mesh), INTENT(IN) :: mesh
    INTEGER, INTENT(IN) :: degree
    TYPE(native_mesh_data), INTENT(OUT) :: output
    TYPE(edge_table) :: edges
    TYPE(msh_numbering) :: numbers
    INTEGER :: segment, edge, ends(2)

    CALL build_edges(mesh,edges)
    CALL number_mesh_nodes(mesh,degree,edges,numbers)
    CALL MOVE_ALLOC(numbers%xy,output%xy)
    output%cells = TRANSPOSE(numbers%cells)
    output%flags = mesh%wall(3,:)
    output%parents = mesh%tags(1,:)
    ALLOCATE(output%boundaries(SIZE(output%flags),degree+1))
    DO segment = 1,SIZE(output%flags)
       ends = mesh%wall(1:2,segment)
       edge = edges%lookup(ends(1),ends(2))
       output%boundaries(segment,[1,degree+1]) = numbers%corners(ends)
       output%boundaries(segment,2:degree) = oriented_edge_nodes(numbers,edges,edge,ends(1))
    ENDDO
  END SUBROUTINE

  ! Both boundary formats traverse interior nodes from the first endpoint.
  PURE FUNCTION oriented_edge_nodes(numbers,edges,edge,first_vertex) RESULT(nodes)
    TYPE(msh_numbering), INTENT(IN) :: numbers
    TYPE(edge_table), INTENT(IN) :: edges
    INTEGER, INTENT(IN) :: edge, first_vertex
    INTEGER :: nodes(SIZE(numbers%edge_nodes,1))

    IF (first_vertex == edges%ends(1,edge)) THEN
       nodes = numbers%edge_nodes(:,edge)
    ELSE
       nodes = numbers%edge_nodes(SIZE(nodes):1:-1,edge)
    ENDIF
  END FUNCTION

  SUBROUTINE number_mesh_nodes(mesh,degree,edges,numbers)
    TYPE(candidate_mesh), INTENT(IN) :: mesh
    INTEGER, INTENT(IN) :: degree
    TYPE(edge_table), INTENT(IN) :: edges
    TYPE(msh_numbering), INTENT(OUT) :: numbers
    INTEGER :: cell_count, nodes_per_cell, interior_per_cell, total_nodes, cell, side, node

    cell_count = SIZE(mesh%vertex,2)
    nodes_per_cell = SIZE(mesh%xy,1)
    interior_per_cell = nodes_per_cell - 3*degree
    ALLOCATE(numbers%corners(SIZE(edges%head)),source=0)
    DO cell = 1,cell_count
       numbers%corners(mesh%vertex(:,cell)) = 1
    ENDDO
    total_nodes = SUM(numbers%corners) + (degree-1)*edges%count + interior_per_cell*cell_count
    ALLOCATE(numbers%xy(total_nodes,2),numbers%edge_nodes(degree-1,edges%count),numbers%cells(nodes_per_cell,cell_count))
    numbers%corners = 0
    numbers%edge_nodes = 0
    DO cell = 1,cell_count
       DO side = 1,3
          CALL number_triangle_side(mesh,cell,side,degree,edges,numbers)
       ENDDO
       DO node = nodes_per_cell-interior_per_cell+1,nodes_per_cell
          numbers%cells(node,cell) = 0
          CALL assign_node(numbers%cells(node,cell),mesh%xy(node,:,cell),numbers%xy,numbers%node_count)
       ENDDO
    ENDDO
  END SUBROUTINE

  SUBROUTINE number_triangle_side(mesh,cell,side,degree,edges,numbers)
    TYPE(candidate_mesh), INTENT(IN) :: mesh
    INTEGER, INTENT(IN) :: cell, side, degree
    TYPE(edge_table), INTENT(IN) :: edges
    TYPE(msh_numbering), INTENT(INOUT) :: numbers
    INTEGER :: vertex, edge, step, local_node, edge_node
    vertex = mesh%vertex(side,cell)
    CALL assign_node(numbers%corners(vertex),mesh%xy(side,:,cell),numbers%xy,numbers%node_count)
    numbers%cells(side,cell) = numbers%corners(vertex)
    edge = edges%cell(side,cell)
    DO step = 1,degree-1
       local_node = 3+(side-1)*(degree-1)+step
       edge_node = MERGE(step,degree-step,vertex == edges%ends(1,edge))
       CALL assign_node(numbers%edge_nodes(edge_node,edge),mesh%xy(local_node,:,cell),numbers%xy,numbers%node_count)
       numbers%cells(local_node,cell) = numbers%edge_nodes(edge_node,edge)
    ENDDO
  END SUBROUTINE

  SUBROUTINE assign_node(tag,point,coordinates,node_count)
    REAL*8, INTENT(INOUT) :: coordinates(:,:)
    INTEGER, INTENT(INOUT) :: tag, node_count
    REAL*8, INTENT(IN) :: point(2)
    IF (tag /= 0) RETURN
    node_count = node_count+1
    tag = node_count
    coordinates(tag,:) = point
  END SUBROUTINE

  SUBROUTINE copy_msh_header(path,unit,io_status)
    CHARACTER(*), INTENT(IN) :: path
    INTEGER, INTENT(IN) :: unit
    INTEGER, INTENT(OUT) :: io_status
    INTEGER :: original
    CHARACTER(4096) :: line
    OPEN(NEWUNIT=original,FILE=path,STATUS='old',ACTION='read',IOSTAT=io_status)
    IF (io_status /= 0) RETURN
    DO
       READ(original,'(A)',IOSTAT=io_status) line
       IF (io_status /= 0) EXIT
       WRITE(unit,'(A)',IOSTAT=io_status) TRIM(line)
       IF (io_status /= 0 .OR. line == '$Nodes') EXIT
    ENDDO
    CLOSE(original)
  END SUBROUTINE

  SUBROUTINE write_nodes(unit,numbers,io_status)
    INTEGER, INTENT(IN) :: unit
    TYPE(msh_numbering), INTENT(IN) :: numbers
    INTEGER, INTENT(OUT) :: io_status
    INTEGER :: node
    WRITE(unit,'(I0)',IOSTAT=io_status) numbers%node_count
    IF (io_status /= 0) RETURN
    DO node = 1,numbers%node_count
       WRITE(unit,'(I0,2(1X,ES24.16E3),A)',IOSTAT=io_status) node,numbers%xy(node,:),' 0'
       IF (io_status /= 0) RETURN
    ENDDO
  END SUBROUTINE

  SUBROUTINE write_elements(unit,mesh,degree,edges,numbers,io_status)
    INTEGER, INTENT(IN) :: unit, degree
    TYPE(candidate_mesh), INTENT(IN) :: mesh
    TYPE(edge_table), INTENT(IN) :: edges
    TYPE(msh_numbering), INTENT(IN) :: numbers
    INTEGER, INTENT(OUT) :: io_status
    INTEGER :: segment, edge, wall_nodes(degree+1), cell, wall_count
    wall_count = SIZE(mesh%wall,2)
    WRITE(unit,'(A,/,A,/,I0)',IOSTAT=io_status) '$EndNodes','$Elements',wall_count+SIZE(numbers%cells,2)
    IF (io_status /= 0) RETURN
    DO segment = 1,wall_count
       edge = edges%lookup(mesh%wall(1,segment),mesh%wall(2,segment))
       IF (edge == 0) THEN
          io_status = 1
          RETURN
       ENDIF
       wall_nodes(:2) = numbers%corners(mesh%wall(:2,segment))
       wall_nodes(3:) = oriented_edge_nodes(numbers,edges,edge,mesh%wall(1,segment))
       WRITE(unit,'(*(I0,1X))',IOSTAT=io_status) segment,mesh%line_type,2,mesh%wall(3:4,segment),wall_nodes
       IF (io_status /= 0) RETURN
    ENDDO
    DO cell = 1,SIZE(numbers%cells,2)
       WRITE(unit,'(*(I0,1X))',IOSTAT=io_status) wall_count+cell,mesh%triangle_type,2,mesh%tags(:,cell),numbers%cells(:,cell)
       IF (io_status /= 0) RETURN
    ENDDO
    WRITE(unit,'(A)',IOSTAT=io_status) '$EndElements'
  END SUBROUTINE
END MODULE

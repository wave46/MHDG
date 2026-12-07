MODULE adaptivity_mesher_module
  USE iso_c_binding, ONLY: c_size_t
  USE ieee_arithmetic, ONLY: ieee_is_finite
  USE gmsh, ONLY: gmsh_t
  USE reference_element, ONLY: bernstein_basis
  USE LinearAlgebra, ONLY: invert_matrix
  USE solver_status, ONLY: solver_status_t,solve_retry,solve_success
  IMPLICIT NONE
  PRIVATE
  PUBLIC :: generate_candidate,positive_triangle_jacobian,gmsh_triangle_nodes
  PUBLIC :: gmsh_bernstein_transform, triangle_control_differences, bernstein_index
  TYPE :: curve_spacing
     REAL*8, ALLOCATABLE :: u(:),length(:)
  END TYPE
CONTAINS
  SUBROUTINE generate_candidate(gm,order,limit,max_repairs,status,x,faces)
    TYPE(gmsh_t), INTENT(IN) :: gm
    INTEGER, INTENT(IN) :: order,limit,max_repairs
    TYPE(solver_status_t), INTENT(OUT) :: status
    REAL*8, INTENT(IN) :: x(:,:)
    INTEGER, INTENT(IN) :: faces(:,:)
    TYPE(curve_spacing), ALLOCATABLE :: donor(:)
    INTEGER :: attempt,ierr
    INTEGER(c_size_t), ALLOCATABLE :: folded(:,:)

    status = solver_status_t()
    CALL gm%option%setNumber('Mesh.ElementOrder',1.d0)
    DO attempt=0,max_repairs
       CALL gm%model%mesh%generate(2,ierr=ierr)
       IF (ierr/=0) THEN
          status = solver_status_t(solve_retry,ierr,'Gmsh failed to generate the adaptive surface mesh')
          RETURN
       ENDIF
       CALL check_cell_limit(gm,limit,status)
       IF (status%outcome/=solve_success) RETURN
       IF (order==1) RETURN
       CALL gm%model%mesh%setOrder(order)

       CALL folded_triangle_corners(gm,order,folded,status)
       IF (status%outcome/=solve_success) RETURN
       IF (SIZE(folded,2)==0) RETURN
       IF (attempt==max_repairs) EXIT
       CALL split_folded_boundary_edges(gm,folded,x,faces,donor,status)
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
       status = solver_status_t(solve_retry,0,'Adaptive mesh contains no triangles of the requested order')
       RETURN
    ENDIF
    CALL gm%model%mesh%getElementQualities(tags,quality,'minSJ')
    folded = .NOT.ieee_is_finite(quality) .OR. quality<=0.d0
    IF (ANY(folded)) CALL recheck_flagged_triangles(gm,order,nodes,folded)
    ALLOCATE(corners(3,COUNT(folded)))
    IF (SIZE(corners,2)==0) RETURN
    nodes_per_triangle = SIZE(nodes)/SIZE(tags)
    DO i=1,3
       corners(i,:) = PACK(nodes(i::nodes_per_triangle),folded)
    END DO
  END SUBROUTINE folded_triangle_corners

  SUBROUTINE recheck_flagged_triangles(gm,order,nodes,folded)
    TYPE(gmsh_t), INTENT(IN) :: gm
    INTEGER, INTENT(IN) :: order
    INTEGER(c_size_t), INTENT(IN) :: nodes(:)
    LOGICAL, INTENT(INOUT) :: folded(:)
    REAL*8, ALLOCATABLE :: transform(:,:),xy(:,:),point(:),parametric(:)
    INTEGER :: dim,n,cell,node,entity

    n = SIZE(nodes)/SIZE(folded)
    ALLOCATE(transform(n,n),xy(n,2))
    CALL gmsh_bernstein_transform(order,transform)

    DO cell=1,SIZE(folded)
       IF (.NOT.folded(cell)) CYCLE
       DO node=1,n
          CALL gm%model%mesh%getNode(INT(nodes((cell-1)*n+node)),point,parametric,dim,entity)
          xy(node,:) = point(1:2)
       ENDDO
       folded(cell) = .NOT.positive_triangle_jacobian(order,transform,xy)
    ENDDO
  END SUBROUTINE recheck_flagged_triangles

  ! Complete Gmsh triangles number each ring by its three vertices and then
  ! by the interior nodes of its three directed edges. One lattice step inwards
  ! starts a triangle of degree p-3 with the same ordering.
  PURE FUNCTION gmsh_triangle_nodes(p) RESULT(barycentric)
    INTEGER, INTENT(IN) :: p
    REAL*8 :: barycentric((p+1)*(p+2)/2,3)
    INTEGER :: inset,side,corners(2,3),edge,next,step,node

    node = 0
    DO inset=0,p/3
       side = p-3*inset
       corners(:,1) = [inset,inset]
       corners(:,2) = [inset+side,inset]
       corners(:,3) = [inset,inset+side]
       IF (side==0) THEN
          barycentric(node+1,1:2) = corners(:,1)
          EXIT
       ENDIF
       barycentric(node+1:node+3,1:2) = TRANSPOSE(corners)
       node = node+3
       DO edge=1,3
          next = MOD(edge,3)+1
          DO step=1,side-1
             node = node+1
             barycentric(node,1:2) = corners(:,edge)+step*((corners(:,next)-corners(:,edge))/side)
          ENDDO
       ENDDO
    ENDDO
    barycentric(:,1:2) = barycentric(:,1:2)*(1.d0/p)
    barycentric(:,3) = 1.d0-SUM(barycentric(:,1:2),DIM=2)
  END FUNCTION gmsh_triangle_nodes

  SUBROUTINE gmsh_bernstein_transform(order,transform,nodes)
    INTEGER, INTENT(IN) :: order
    REAL*8, INTENT(OUT) :: transform(:,:)
    REAL*8, INTENT(OUT), OPTIONAL :: nodes(:,:)
    REAL*8 :: barycentric(SIZE(transform,1),3)

    barycentric = gmsh_triangle_nodes(order)
    CALL invert_matrix(bernstein_basis(barycentric,order),transform)
    IF (PRESENT(nodes)) nodes = barycentric
  END SUBROUTINE

  ! Differences of adjacent Bernstein controls, in the two reference directions.
  ! Multiply by the polynomial degree to obtain derivative controls.
  PURE SUBROUTINE triangle_control_differences(order,transform,local_xy,delta_r,delta_s,powers)
    INTEGER, INTENT(IN) :: order
    REAL*8, INTENT(IN) :: transform(:,:), local_xy(:,:)
    REAL*8, INTENT(OUT) :: delta_r(:,:), delta_s(:,:)
    INTEGER, OPTIONAL, INTENT(OUT) :: powers(:,:)
    REAL*8 :: controls(SIZE(local_xy,1),2)
    INTEGER :: power_r, power_s, term, origin

    controls = MATMUL(transform,local_xy)
    DO power_r = 0,order-1
       DO power_s = 0,order-1-power_r
          term = bernstein_index(order-1,power_r,power_s)
          origin = bernstein_index(order,power_r,power_s)
          delta_r(:,term) = controls(origin+order-power_r+1,:) - controls(origin,:)
          delta_s(:,term) = controls(origin+1,:) - controls(origin,:)
          IF (PRESENT(powers)) powers(:,term) = [power_r,power_s]
       ENDDO
    ENDDO
  END SUBROUTINE

  PURE INTEGER FUNCTION bernstein_index(degree,power_r,power_s)
    INTEGER, INTENT(IN) :: degree, power_r, power_s
    ! Row power_r contains degree-power_r+1 coefficients, in increasing power_s.
    bernstein_index = 1 + power_r*(degree+1)-power_r*(power_r-1)/2 + power_s
  END FUNCTION

  ! Each Jacobian column is a convex combination of its Bernstein derivative
  ! controls. Positive determinants for every pair certify the entire triangle.
  PURE LOGICAL FUNCTION positive_triangle_jacobian(order,transform,xy) RESULT(positive)
    INTEGER, INTENT(IN) :: order
    REAL*8, INTENT(IN) :: transform(:,:),xy(:,:)
    REAL*8 :: dr(2,order*(order+1)/2),ds(2,order*(order+1)/2)
    REAL*8 :: margin,local_xy(SIZE(xy,1),2)
    INTEGER :: term

    local_xy = xy-SPREAD(xy(1,:),1,SIZE(xy,1))
    CALL triangle_control_differences(order,transform,local_xy,dr,ds)
    margin = 64.d0*EPSILON(1.d0)*SIZE(xy,1)*MAXVAL(SUM(ABS(transform),DIM=2))*MAXVAL(ABS(local_xy))**2
    positive = .FALSE.
    DO term=1,SIZE(dr,2)
       IF (.NOT.ALL(dr(1,term)*ds(2,:)-dr(2,term)*ds(1,:)>margin)) RETURN
    ENDDO
    positive = .TRUE.
  END FUNCTION positive_triangle_jacobian

  SUBROUTINE donor_boundary_spacing(gm,curves,x,faces,donor)
    TYPE(gmsh_t), INTENT(IN) :: gm
    INTEGER, INTENT(IN) :: curves(:,:),faces(:,:)
    REAL*8, INTENT(IN) :: x(:,:)
    TYPE(curve_spacing), ALLOCATABLE, INTENT(OUT) :: donor(:)
    REAL*8 :: mid(3,SIZE(faces,1)),closest(SIZE(faces,1)),distance(SIZE(faces,1)),length(SIZE(faces,1))
    REAL*8 :: parameter(SIZE(faces,1))
    REAL*8, ALLOCATABLE :: projected(:),u(:)
    INTEGER :: owner(SIZE(faces,1)),face,curve,n

    n = SIZE(faces,2)
    mid(3,:) = 0.d0
    DO face=1,SIZE(faces,1)
       mid(1:2,face) = (x(faces(face,(n+1)/2),:)+x(faces(face,(n+2)/2),:))/2
       length(face) = NORM2(x(faces(face,1),:)-x(faces(face,n),:))
    ENDDO
    ! Assign a donor face to one CAD curve, including near corners and narrow gaps.
    closest = HUGE(1.d0)
    DO curve=1,SIZE(curves,2)
       CALL gm%model%getClosestPoint(1,curves(2,curve),RESHAPE(mid,[SIZE(mid)]),projected,u)
       distance = NORM2(RESHAPE(projected,SHAPE(mid))-mid,DIM=1)
       WHERE (distance<closest)
          closest = distance
          owner = curve
          parameter = u
       END WHERE
    ENDDO
    ALLOCATE(donor(SIZE(curves,2)))
    DO curve=1,SIZE(donor)
       donor(curve)%u = PACK(parameter,owner==curve)
       donor(curve)%length = PACK(length,owner==curve)
    ENDDO
  END SUBROUTINE donor_boundary_spacing

  SUBROUTINE split_folded_boundary_edges(gm,folded,x,faces,donor,status)
    TYPE(gmsh_t), INTENT(IN) :: gm
    INTEGER(c_size_t), INTENT(IN) :: folded(:,:)
    REAL*8, INTENT(IN) :: x(:,:)
    INTEGER, INTENT(IN) :: faces(:,:)
    TYPE(curve_spacing), ALLOCATABLE, INTENT(INOUT) :: donor(:)
    TYPE(solver_status_t), INTENT(INOUT) :: status
    INTEGER, ALLOCATABLE :: surfaces(:,:),boundary(:,:),curves(:,:)
    INTEGER(c_size_t), ALLOCATABLE :: tags(:),nodes(:)
    INTEGER(c_size_t) :: next_node
    INTEGER :: curve,tag,line,edge
    REAL*8 :: renumber
    LOGICAL :: repaired
    LOGICAL, ALLOCATABLE :: split(:)

    CALL gm%model%getEntities(surfaces,2)
    CALL gm%model%getBoundary(surfaces,boundary,combined=.TRUE.,oriented=.FALSE.)
    IF (.NOT.ALLOCATED(donor)) THEN
       CALL donor_boundary_spacing(gm,boundary,x,faces,donor)
       ! All retained lines, including surface interfaces, already have their CAD orientation.
       CALL gm%model%getEntities(curves,1)
       DO curve=1,SIZE(curves,2)
          CALL gm%model%mesh%setReverse(1,curves(2,curve),.FALSE.)
       ENDDO
    ENDIF
    CALL gm%model%mesh%clear(dimTags=surfaces)
    ! Keep the corner tags from the geometry check while discarding high-order nodes.
    CALL gm%option%getNumber('Mesh.Renumber',renumber)
    CALL gm%option%setNumber('Mesh.Renumber',0.d0)
    CALL gm%model%mesh%setOrder(1)
    CALL gm%option%setNumber('Mesh.Renumber',renumber)
    CALL gm%model%mesh%getMaxNodeTag(next_node)
    line = gm%model%mesh%getElementType('Line',1)
    repaired = .FALSE.
    DO curve=1,SIZE(boundary,2)
       tag = boundary(2,curve)
       CALL gm%model%mesh%getElementsByType(line,tags,nodes,tag=tag)
       split = [(edge_on_folded_triangle(nodes(2*edge-1:2*edge),folded),edge=1,SIZE(tags))]
       IF (.NOT.ANY(split)) CYCLE
       CALL subdivide_curve(gm,tag,line,nodes,split,donor(curve),next_node)
       repaired = .TRUE.
    ENDDO
    IF (.NOT.repaired) status = solver_status_t(solve_retry,0,'Inverted triangle has no repairable boundary edge')
    CALL gm%option%setNumber('Mesh.MeshOnlyEmpty',1.d0)
  END SUBROUTINE split_folded_boundary_edges

  SUBROUTINE subdivide_curve(gm,tag,line,nodes,split,donor,next_node)
    TYPE(gmsh_t), INTENT(IN) :: gm
    INTEGER, INTENT(IN) :: tag,line
    INTEGER(c_size_t), INTENT(IN) :: nodes(:)
    LOGICAL, INTENT(IN) :: split(:)
    TYPE(curve_spacing), INTENT(IN) :: donor
    INTEGER(c_size_t), INTENT(INOUT) :: next_node
    INTEGER(c_size_t), ALLOCATABLE :: old_tags(:)
    REAL*8, ALLOCATABLE :: xyz(:),parameters(:),lo(:),hi(:)
    INTEGER, ALLOCATABLE :: endpoints(:,:)
    INTEGER(c_size_t) :: ends(2)
    INTEGER :: edge

    ! Rebuild the P1 lines on this curve. CAD endpoint nodes belong to vertices.
    CALL gm%model%mesh%getNodes(old_tags,xyz,parameters,dim=1,tag=tag)
    CALL gm%model%mesh%clear(dimTags=RESHAPE([1,tag],[2,1]))
    CALL gm%model%mesh%addNodes(1,tag,old_tags,xyz,parameters)
    CALL gm%model%getBoundary(RESHAPE([1,tag],[2,1]),endpoints,combined=.TRUE.,oriented=.TRUE.)
    CALL gm%model%getParametrizationBounds(1,tag,lo,hi)
    DO edge=1,SIZE(split)
       ends = nodes(2*edge-1:2*edge)
       IF (split(edge)) THEN
          CALL subdivide_edge(gm,tag,line,ends,donor,lo(1),hi(1),SIZE(endpoints,2)==0,next_node)
       ELSE
          CALL gm%model%mesh%addElementsByType(tag,line,[INTEGER(c_size_t)::],ends)
       ENDIF
    ENDDO
  END SUBROUTINE subdivide_curve

  SUBROUTINE subdivide_edge(gm,tag,line,ends,donor,lo,hi,closed,next_node)
    TYPE(gmsh_t), INTENT(IN) :: gm
    INTEGER, INTENT(IN) :: tag,line
    INTEGER(c_size_t), INTENT(IN) :: ends(2)
    TYPE(curve_spacing), INTENT(IN) :: donor
    REAL*8, INTENT(IN) :: lo,hi
    LOGICAL, INTENT(IN) :: closed
    INTEGER(c_size_t), INTENT(INOUT) :: next_node
    INTEGER, PARAMETER :: max_segments = 4
    INTEGER(c_size_t) :: chain(max_segments+1),segments(2*max_segments)
    REAL*8, ALLOCATABLE :: point(:),u(:)
    REAL*8 :: corners(3,2),mid,position,distance(SIZE(donor%u))
    INTEGER :: i,dim,entity,count,nearest

    DO i=1,2
       CALL gm%model%mesh%getNode(INT(ends(i)),point,u,dim,entity)
       corners(:,i) = point
    ENDDO
    CALL gm%model%getParametrization(1,tag,RESHAPE(corners,[6]),u)
    ! Unwrap the interval across the seam of a closed curve.
    IF (closed .AND. ABS(u(2)-u(1))>(hi-lo)/2) THEN
       i = MINLOC(u,DIM=1)
       u(i) = u(i)+hi-lo
    ENDIF
    count = 2
    IF (SIZE(donor%u)>0) THEN
       mid = SUM(u)/2
       IF (closed) mid = lo+MODULO(mid-lo,hi-lo)
       distance = ABS(donor%u-mid)
       IF (closed) distance = MIN(distance,hi-lo-distance)
       nearest = MINLOC(distance,DIM=1)
       count = MAX(2,CEILING(MIN(DBLE(max_segments),NORM2(corners(:,1)-corners(:,2))/donor%length(nearest))))
    ENDIF

    chain(1) = ends(1)
    chain(count+1) = ends(2)
    DO i=1,count-1
       position = u(1)+(u(2)-u(1))*i/count
       IF (closed) position = lo+MODULO(position-lo,hi-lo)
       CALL gm%model%getValue(1,tag,[position],point)
       next_node = next_node+1
       chain(i+1) = next_node
       CALL gm%model%mesh%addNodes(1,tag,[next_node],point,[position])
    ENDDO
    segments(1:2*count:2) = chain(1:count)
    segments(2:2*count:2) = chain(2:count+1)
    CALL gm%model%mesh%addElementsByType(tag,line,[INTEGER(c_size_t)::],segments(:2*count))
  END SUBROUTINE subdivide_edge

  PURE LOGICAL FUNCTION edge_on_folded_triangle(edge,folded)
    INTEGER(c_size_t), INTENT(IN) :: edge(2),folded(:,:)
    INTEGER :: cell
    DO cell=1,SIZE(folded,2)
       IF (ANY(folded(:,cell)==edge(1)) .AND. ANY(folded(:,cell)==edge(2))) EXIT
    END DO
    edge_on_folded_triangle = cell<=SIZE(folded,2)
  END FUNCTION edge_on_folded_triangle

END MODULE adaptivity_mesher_module

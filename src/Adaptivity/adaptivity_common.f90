!************************************************************
! project: MHDG
! file: inout.f90
! date: 06/09/2016
! Module for schock capturing adaptivity
!************************************************************

MODULE adaptivity_common_module
  USE, INTRINSIC :: iso_c_binding, ONLY: c_double, c_int, c_size_t
  USE field_repair, ONLY: check_adaptive_field
  USE adaptivity_mesher_module, ONLY: generate_candidate
  USE globals, ONLY: adapt, input, evaluator_gradient_length, evaluator_gradient_estimator, free_mesh, geom, Mesh, phys, refElPol, switch
  USE MPI_OMP, ONLY: MPIvar
  USE reference_element, ONLY: create_reference_element, free_reference_element_pol
  USE gmsh, ONLY: gmsh_t
  USE GMSH_io_module, ONLY: load_gmsh_mesh
  USE solver_status, ONLY: solver_status_t, solve_success, solve_retry
  IMPLICIT NONE
  PRIVATE

  PUBLIC :: adaptivity_console_output
  PUBLIC :: calculate_h_map_elements
  PUBLIC :: vertex_target_widths
  PUBLIC :: combine_h_target_ind_est
  PUBLIC :: gmsh_create_from_widths
  PUBLIC :: load_new_mesh_gmsh
  PUBLIC :: quicksort_int
  PUBLIC :: save_copy_new_mesh
  PUBLIC :: mesh_from_geometry
  PUBLIC :: set_order_mesh
  PUBLIC :: unique_1D
  PUBLIC :: unique_stable

  TYPE :: gmsh_entity_mesh_data
     INTEGER :: dimension = -1
     INTEGER :: tag = -1
     INTEGER :: element_type = -1
     INTEGER(c_size_t), ALLOCATABLE :: element_tags(:)
     INTEGER(c_size_t), ALLOCATABLE :: node_tags(:)
  END TYPE gmsh_entity_mesh_data

CONTAINS

   SUBROUTINE adaptivity_console_output()
      CHARACTER(1024) :: buffer

      IF (adapt%evaluator==evaluator_gradient_estimator) THEN
         buffer = "         GRADIENT-LENGTH + ESTIMATOR SIZING      "
         IF (adapt%shockcp_adapt>0) buffer = "      GRADIENT-LENGTH + ESTIMATOR + INDICATOR    "
      ELSEIF (adapt%evaluator==evaluator_gradient_length) THEN
         buffer = "            GRADIENT-LENGTH SIZING               "
         IF (adapt%shockcp_adapt>0) buffer = "         GRADIENT-LENGTH + INDICATOR SIZING      "
      ELSEIF ((adapt%evaluator .EQ. 2)) THEN
         buffer = "            ADAPTIVITY ESTIMATOR                 "
      ELSEIF ((adapt%evaluator .EQ. 1)) THEN
         buffer = "            ADAPTIVITY INDICATOR                 "
      ELSEIF((adapt%evaluator .EQ. 0)) THEN
         buffer = "        ADAPTIVITY ESTIMATOR-INDICATOR           "
      ENDIF

      IF(MPIvar%glob_id .EQ. 0) THEN
         WRITE(*,*) "*************************************************"
         WRITE(*,*) TRIM(buffer)
         WRITE(*,*) "*************************************************"
      ENDIF

   ENDSUBROUTINE adaptivity_console_output

   SUBROUTINE calculate_h_map_elements(nodes,connectivity,h_map,shape)
      REAL*8, INTENT(IN) :: nodes(:,:)
      INTEGER, INTENT(IN) :: connectivity(:,:)
      REAL*8, INTENT(OUT) :: h_map(:)
      REAL*8, OPTIONAL, INTENT(IN) :: shape(:,:) ! Sxx, Sxy, Syy at each vertex
      INTEGER :: cell,corners(3)
      REAL*8 :: tensor(3)

      DO cell=1,SIZE(connectivity,1)
         corners = connectivity(cell,1:3)
         IF (PRESENT(shape)) THEN
            tensor = SUM(shape(:,corners),DIM=2)/3.d0
            h_map(cell) = triangle_max_edge(nodes,corners,tensor)
         ELSE
            h_map(cell) = triangle_max_edge(nodes,corners)
         ENDIF
      ENDDO
   END SUBROUTINE calculate_h_map_elements

   PURE FUNCTION triangle_max_edge(nodes,corners,tensor) RESULT(max_edge)
      REAL*8, INTENT(IN) :: nodes(:,:)
      INTEGER, INTENT(IN) :: corners(3)
      REAL*8, OPTIONAL, INTENT(IN) :: tensor(3)
      REAL*8 :: max_edge, length, edge(SIZE(nodes,2))
      INTEGER :: i,j

      max_edge = 0.d0
      DO i=1,3
         j = MOD(i,3)+1
         edge = nodes(corners(i),:) - nodes(corners(j),:)
         IF (PRESENT(tensor)) THEN
            length = SQRT(tensor(1)*edge(1)**2 + 2.d0*tensor(2)*edge(1)*edge(2) + tensor(3)*edge(2)**2)
         ELSE
            length = NORM2(edge)
         ENDIF
         max_edge = MAX(max_edge,length)
      ENDDO
   END FUNCTION triangle_max_edge

   SUBROUTINE vertex_target_widths(element_targets,triangles,width,gradient_width,estimator_targets)
      REAL*8, INTENT(IN) :: element_targets(:)
      INTEGER, INTENT(IN) :: triangles(:,:)
      REAL*8, INTENT(OUT) :: width(:)
      REAL*8, OPTIONAL, INTENT(IN) :: gradient_width(:), estimator_targets(:)
      INTEGER :: cell, corners(3)

      IF (PRESENT(gradient_width)) THEN
         IF (PRESENT(estimator_targets)) THEN
            CALL averaged_target_widths(estimator_targets,triangles,width)
            width = MIN(width,gradient_width)
         ELSE
            width = gradient_width
         ENDIF
         ! A marked triangle caps the width at each of its corners.
         DO cell=1,SIZE(triangles,1)
            corners = triangles(cell,1:3)
            width(corners) = MIN(width(corners),element_targets(cell))
         END DO
      ELSE
         CALL averaged_target_widths(element_targets,triangles,width)
      ENDIF
      width = MAX(adapt%mesh_size_min,MIN(width,adapt%mesh_size_max))
   END SUBROUTINE vertex_target_widths

   SUBROUTINE averaged_target_widths(element_targets, connectivity, node_targets)
      REAL*8, INTENT(IN)  :: element_targets(:)
      INTEGER, INTENT(IN) :: connectivity(:,:)
      REAL*8, INTENT(OUT) :: node_targets(:)
      INTEGER, ALLOCATABLE :: node_counts(:)
      INTEGER              :: i, j, node
      REAL*8 :: size_quantum

      ALLOCATE(node_counts(SIZE(node_targets)))
      node_targets = 0.d0
      node_counts = 0
      DO i = 1, SIZE(connectivity,1)
         DO j = 1, SIZE(connectivity,2)
            node = connectivity(i,j)
            node_targets(node) = node_targets(node) + element_targets(i)
            node_counts(node) = node_counts(node) + 1
         ENDDO
      ENDDO

      DO node = 1, SIZE(node_targets)
         IF (node_counts(node) .GT. 0) &
            node_targets(node) = node_targets(node)/REAL(node_counts(node), KIND=8)
      ENDDO
      size_quantum = 2.d-3*adapt%mesh_size_min
      WHERE (node_targets>0.d0) node_targets = size_quantum*ANINT(node_targets/size_quantum)
      DEALLOCATE(node_counts)
   END SUBROUTINE averaged_target_widths


   SUBROUTINE load_new_mesh_gmsh(order)
      USE preprocess, ONLY: mesh_preprocess_serial
      INTEGER, INTENT(IN) :: order
      INTEGER                     :: ierr

      IF(MPIvar%glob_id .EQ. 0) THEN
         WRITE(*,*) "********** Loading new mesh  **********"
      ENDIF

      CALL free_mesh

      CALL free_reference_element_pol(refElPol)
      CALL create_reference_element(refElPol,2,order, verbose = 0)

      IF((switch%testcase .GE. 60) .AND. (switch%testcase .LT. 80)) THEN
         CALL load_gmsh_mesh("./res/temp",0)
      ELSE
         CALL load_gmsh_mesh("./res/temp",1)
      ENDIF

      CALL mesh_preprocess_serial(ierr)
      IF (ierr == 0) ERROR STOP 'Invalid boundary connectivity in adaptive mesh'

      ! Transfer uses physical R,Z on both meshes. load_gmsh_mesh already applied R0.
      Mesh%X = Mesh%X*phys%lscale

   END SUBROUTINE load_new_mesh_gmsh

   SUBROUTINE combine_h_target_ind_est(h_map_elements,h_target_elements_est,h_target_elements_ind,h_target_elements)
      REAL*8, INTENT(IN) :: h_map_elements(:)
      REAL*8, INTENT(IN) :: h_target_elements_est(:)
      REAL*8, INTENT(IN) :: h_target_elements_ind(:)
      REAL*8, INTENT(OUT) :: h_target_elements(:)
      REAL*8, PARAMETER :: tol = 1.0E-10
      
      h_target_elements = h_target_elements_est
      ! An inactive indicator returns the current size: retain estimator
      ! coarsening there. When it requests refinement, use the smaller target.
      WHERE(ABS(h_target_elements_ind-h_map_elements) .GT. tol)
         h_target_elements = MIN(h_target_elements_est,h_target_elements_ind)
      END WHERE
   ENDSUBROUTINE combine_h_target_ind_est

  SUBROUTINE mesh_from_geometry(geometry, requested_order, filename)
    USE, INTRINSIC :: iso_fortran_env, ONLY: error_unit
    USE mpi, ONLY: MPI_ABORT, MPI_BARRIER, MPI_COMM_WORLD

    CHARACTER(*), INTENT(IN) :: geometry, filename
    INTEGER, INTENT(IN) :: requested_order
    TYPE(gmsh_t) :: gm
    INTEGER(c_int), ALLOCATABLE :: groups(:,:), surfaces(:), domains(:,:), boundary(:,:), tags(:), types(:)
    INTEGER(c_int), ALLOCATABLE :: oriented_curves(:,:)
    INTEGER(c_size_t), ALLOCATABLE :: elements(:), nodes(:)
    REAL(c_double), ALLOCATABLE :: xyz(:), parameters(:)
    REAL(c_double) :: corners(2,3), edge1(2), edge2(2), signed_area
    INTEGER(c_int) :: entity_dim, entity_tag
    INTEGER :: status, launch_status, i, j, orientation, curve
    LOGICAL :: exists
    CHARACTER(1024) :: error_message

    IF (MPIvar%glob_id == 0) THEN
       INQUIRE(FILE=geometry, EXIST=exists)
       IF (.NOT. exists) CALL fail('geometry file does not exist')
       CALL execute_command_line('mkdir -p res', cmdstat=launch_status, exitstat=status)
       IF (launch_status /= 0) CALL fail('could not start mkdir for res/')
       IF (status /= 0) CALL fail('could not create res/')
       CALL gm%initialize(readConfigFiles=.FALSE., ierr=status)
       IF (status /= 0) CALL fail('could not initialize Gmsh')
       CALL gm%option%setNumber('General.Verbosity',2.d0)
       CALL gm%open(geometry, ierr=status)
       IF (status /= 0) CALL fail('Gmsh could not open the geometry')
       CALL gm%model%getPhysicalGroups(groups, dim=2)
       IF (SIZE(groups,2) /= 1) CALL fail('define one Physical Surface with tag 4')
       IF (groups(2,1) /= 4) CALL fail('define the Physical Surface with tag 4')
       CALL gm%model%getEntitiesForPhysicalGroup(2, 4, surfaces)
       ALLOCATE(domains(2,SIZE(surfaces)))
       domains(1,:) = 2
       domains(2,:) = surfaces
       CALL gm%model%getBoundary(domains, boundary, oriented=.FALSE.)
       IF (SIZE(boundary,2) == 0) CALL fail('the domain has no exterior curves')
       DO i = 1, SIZE(boundary,2)
          CALL gm%model%getPhysicalGroupsForEntity(1, boundary(2,i), tags)
          WRITE(error_message,'(A,I0,A)') 'exterior curve ', boundary(2,i), &
               ' needs one HDG boundary tag (1, 2, 3, 5 or 6)'
          IF (SIZE(tags) /= 1) CALL fail(error_message)
          IF (.NOT. ANY(tags(1) == [1,2,3,5,6])) CALL fail(error_message)
       END DO

       IF (requested_order > 0) CALL gm%option%setNumber('Mesh.ElementOrder', REAL(requested_order,c_double))
       CALL gm%model%mesh%generate(2, ierr=status)
       IF (status /= 0) CALL fail('Gmsh could not generate the poloidal mesh')
       CALL gm%model%mesh%getElementTypes(types, dim=2)
       IF (SIZE(types) /= 1) CALL fail('use triangular elements of a single order')
       IF (.NOT. ANY(types(1) == [2,9,21,23,25,42,43,44])) &
            CALL fail('use complete triangular elements of order 1 through 8')
       ! All triangles of a CAD surface have the same orientation. The HDG
       ! element map takes positively oriented poloidal triangles.
       DO i = 1, SIZE(surfaces)
          CALL gm%model%mesh%getElementsByType(types(1), elements, nodes, tag=INT(surfaces(i)), ierr=status)
          IF (status /= 0) CALL fail('could not read the poloidal elements')
          IF (SIZE(nodes) < 3) CALL fail('the poloidal surface has no triangles')
          DO j = 1, 3
             CALL gm%model%mesh%getNode(INT(nodes(j)), xyz, parameters, entity_dim, entity_tag, ierr=status)
             IF (status /= 0) CALL fail('could not read a triangle vertex')
             corners(:,j) = xyz(1:2)
          END DO
          edge1 = corners(:,2) - corners(:,1)
          edge2 = corners(:,3) - corners(:,1)
          signed_area = edge1(1)*edge2(2) - edge1(2)*edge2(1)
          IF (signed_area == 0.d0) CALL fail('the mesh must enclose an area in the poloidal plane')
          orientation = 1
          IF (signed_area < 0.d0) THEN
             orientation = -1
             CALL gm%model%mesh%reverse(domains(:,i:i), ierr=status)
             IF (status /= 0) CALL fail('could not orient the poloidal mesh')
          END IF
          CALL gm%model%getBoundary(domains(:,i:i), oriented_curves, oriented=.TRUE.)
          DO j = 1, SIZE(oriented_curves,2)
             curve = oriented_curves(2,j)
             IF (orientation*curve > 0) CYCLE
             IF (.NOT. ANY(boundary(2,:) == ABS(curve))) CYCLE
             CALL gm%model%mesh%reverse(RESHAPE([1,ABS(curve)],[2,1]), ierr=status)
             IF (status /= 0) CALL fail('could not orient an exterior edge')
          END DO
       END DO
       CALL gm%option%setNumber('Mesh.MshFileVersion', 2.2d0)
       CALL gm%option%setNumber('Mesh.Binary', 0.d0)
       CALL gm%option%setNumber('Mesh.SaveAll', 0.d0)
       CALL gm%write(filename, ierr=status)
       IF (status /= 0) CALL fail('could not write the generated mesh')
       CALL gm%finalize()
       WRITE(*,'(A)') 'Generated initial mesh from '//TRIM(geometry)//' in '//TRIM(filename)
    END IF
    CALL MPI_BARRIER(MPI_COMM_WORLD, status)

  CONTAINS
    SUBROUTINE fail(message)
      CHARACTER(*), INTENT(IN) :: message
      INTEGER :: abort_status
      WRITE(error_unit,'(A)') 'Unable to mesh '//TRIM(geometry)//': '//TRIM(message)
      FLUSH(error_unit)
      CALL MPI_ABORT(MPI_COMM_WORLD, 1, abort_status)
      ERROR STOP 1
    END SUBROUTINE fail
  END SUBROUTINE mesh_from_geometry

  SUBROUTINE set_order_mesh(mesh_filename, geometry_filename, p, ordered_mesh_name)
    USE mpi, ONLY: MPI_BARRIER, MPI_COMM_WORLD

    CHARACTER(*), INTENT(IN)  :: mesh_filename, geometry_filename
    INTEGER, INTENT(IN)       :: p
    CHARACTER(*), INTENT(OUT) :: ordered_mesh_name
    INTEGER                   :: barrier_error

    IF (LEN_TRIM(geometry_filename) .EQ. 0) &
       CALL mesh_order_error('set_2d_order requires geometry_path')

    ordered_mesh_name = './res/mesh_ordered_input'
    IF (MPIvar%glob_id .EQ. 0) THEN
       WRITE(*,*) 'Increasing mesh order on the supplied CAD geometry.'
       CALL elevate_mesh_order_with_gmsh(TRIM(mesh_filename), TRIM(geometry_filename), &
            TRIM(ordered_mesh_name)//'.msh', p)
    ENDIF
    CALL MPI_BARRIER(MPI_COMM_WORLD, barrier_error)
  END SUBROUTINE set_order_mesh

  SUBROUTINE elevate_mesh_order_with_gmsh(mesh_filename, geometry_filename, output_filename, p)
    CHARACTER(*), INTENT(IN)                   :: mesh_filename, geometry_filename, output_filename
    INTEGER, INTENT(IN)                        :: p
    TYPE(gmsh_t)                               :: gmsh_l
    TYPE(gmsh_entity_mesh_data), ALLOCATABLE   :: source_entities(:)
    INTEGER(c_size_t), ALLOCATABLE             :: source_node_tags(:)
    REAL(c_double), ALLOCATABLE                :: source_coordinates(:)
    INTEGER, ALLOCATABLE                       :: source_node_dimensions(:), source_node_entities(:)
    INTEGER                                    :: source_entity_count

    CALL gmsh_l%initialize()
    CALL gmsh_l%option%setNumber('General.Verbosity', 2.d0)
    CALL gmsh_l%open(mesh_filename)
    CALL capture_source_mesh(gmsh_l, source_node_tags, source_coordinates, source_node_dimensions, &
         source_node_entities, source_entities, source_entity_count)

    CALL gmsh_l%clear()
    CALL gmsh_l%open(geometry_filename)
    CALL classify_cad_point_nodes(gmsh_l, source_coordinates, source_node_dimensions, source_node_entities, &
         source_entities, source_entity_count)
    CALL add_source_nodes_to_cad(gmsh_l, source_node_tags, source_coordinates, source_node_dimensions, &
         source_node_entities)
    CALL add_source_elements_to_cad(gmsh_l, source_entities, source_entity_count)

    CALL gmsh_l%model%mesh%setOrder(p)
    CALL gmsh_l%model%mesh%optimize('HighOrder')
    CALL gmsh_l%option%setNumber('Mesh.MshFileVersion', 2.2d0)
    CALL gmsh_l%write(output_filename)
    CALL gmsh_l%finalize()
  END SUBROUTINE elevate_mesh_order_with_gmsh

  SUBROUTINE capture_source_mesh(gmsh_l, node_tags, coordinates, node_dimensions, node_entities, &
       entity_data, entity_count)
    TYPE(gmsh_t), INTENT(INOUT)                         :: gmsh_l
    INTEGER(c_size_t), ALLOCATABLE, INTENT(OUT)         :: node_tags(:)
    REAL(c_double), ALLOCATABLE, INTENT(OUT)            :: coordinates(:)
    INTEGER, ALLOCATABLE, INTENT(OUT)                   :: node_dimensions(:), node_entities(:)
    TYPE(gmsh_entity_mesh_data), ALLOCATABLE, INTENT(OUT) :: entity_data(:)
    INTEGER, INTENT(OUT)                                :: entity_count
    INTEGER(c_int), ALLOCATABLE                         :: dimension_tags(:,:), element_types(:)
    INTEGER(c_size_t), ALLOCATABLE                      :: entity_node_tags(:)
    REAL(c_double), ALLOCATABLE                         :: unused_coordinates(:), unused_parameters(:)
    INTEGER, ALLOCATABLE                                :: node_index(:)
    INTEGER                                             :: entity, node, position, dimension, tag, source_element_type

    CALL gmsh_l%model%mesh%getNodes(node_tags, coordinates, unused_parameters, returnParametricCoord=.FALSE.)
    IF (SIZE(node_tags) .EQ. 0) CALL mesh_order_error('source mesh has no nodes')
    ALLOCATE(node_index(INT(MAXVAL(node_tags))))
    node_index = 0
    DO node = 1, SIZE(node_tags)
       node_index(INT(node_tags(node))) = node
    ENDDO

    ALLOCATE(node_dimensions(SIZE(node_tags)), node_entities(SIZE(node_tags)))
    node_dimensions = -1
    node_entities = -1
    CALL gmsh_l%model%getEntities(dimension_tags)
    ALLOCATE(entity_data(SIZE(dimension_tags,2)))
    entity_count = 0

    DO entity = 1, SIZE(dimension_tags,2)
       dimension = INT(dimension_tags(1,entity))
       tag = INT(dimension_tags(2,entity))
       IF (dimension .LT. 0 .OR. dimension .GT. 2) CYCLE
       CALL gmsh_l%model%mesh%getNodes(entity_node_tags, unused_coordinates, unused_parameters, &
            dim=dimension, tag=tag, includeBoundary=.FALSE., returnParametricCoord=.FALSE.)
       DO node = 1, SIZE(entity_node_tags)
          position = node_index(INT(entity_node_tags(node)))
          node_dimensions(position) = dimension
          node_entities(position) = tag
       ENDDO

       IF (dimension .EQ. 0) CYCLE
       source_element_type = MERGE(1, 2, dimension .EQ. 1)
       CALL gmsh_l%model%mesh%getElementTypes(element_types, dim=dimension, tag=tag)
       IF (ANY(element_types .NE. source_element_type)) &
          CALL mesh_order_error('set_2d_order requires a first-order line/triangle mesh')
       IF (SIZE(element_types) .EQ. 0) CYCLE

       entity_count = entity_count + 1
       entity_data(entity_count)%dimension = dimension
       entity_data(entity_count)%tag = tag
       entity_data(entity_count)%element_type = source_element_type
       CALL gmsh_l%model%mesh%getElementsByType(source_element_type, &
            entity_data(entity_count)%element_tags, entity_data(entity_count)%node_tags, tag=tag)
    ENDDO

    IF (entity_count .EQ. 0) CALL mesh_order_error('source mesh has no line or triangle elements')
    IF (ANY(node_dimensions .EQ. -1)) CALL mesh_order_error('source mesh contains unclassified nodes')
  END SUBROUTINE capture_source_mesh

  SUBROUTINE classify_cad_point_nodes(gmsh_l, coordinates, node_dimensions, node_entities, &
       entity_data, entity_count)
    TYPE(gmsh_t), INTENT(INOUT)              :: gmsh_l
    REAL(c_double), INTENT(IN)                :: coordinates(:)
    INTEGER, INTENT(INOUT)                    :: node_dimensions(:), node_entities(:)
    TYPE(gmsh_entity_mesh_data), INTENT(IN)   :: entity_data(:)
    INTEGER, INTENT(IN)                       :: entity_count
    INTEGER(c_int), ALLOCATABLE               :: curves(:,:), curve_boundary(:,:)
    INTEGER, ALLOCATABLE                      :: point_tags(:)
    REAL(c_double), ALLOCATABLE               :: point_coordinates(:), no_parameters(:)
    REAL(c_double)                            :: tolerance, distance, nearest_distance, coordinate_scale
    INTEGER                                   :: curve, boundary, point_count, point, node, nearest_node, point_tag

    CALL gmsh_l%model%getEntities(curves, dim=1)
    ALLOCATE(point_tags(MAX(1,2*SIZE(curves,2))), no_parameters(0))
    point_count = 0
    DO curve = 1, SIZE(curves,2)
       IF (.NOT. entity_has_elements(entity_data, entity_count, 1, INT(curves(2,curve)))) CYCLE
       CALL gmsh_l%model%getBoundary(curves(:,curve:curve), curve_boundary, combined=.FALSE., oriented=.FALSE.)
       DO boundary = 1, SIZE(curve_boundary,2)
          IF (curve_boundary(1,boundary) .NE. 0_c_int) CYCLE
          point_tag = ABS(INT(curve_boundary(2,boundary)))
          IF (point_count .EQ. 0 .OR. .NOT. ANY(point_tags(1:point_count) .EQ. point_tag)) THEN
             point_count = point_count + 1
             point_tags(point_count) = point_tag
          ENDIF
       ENDDO
    ENDDO

    coordinate_scale = MAX(1.d0, MAXVAL(coordinates(1::3))-MINVAL(coordinates(1::3)), &
         MAXVAL(coordinates(2::3))-MINVAL(coordinates(2::3)))
    tolerance = 1.d-8*coordinate_scale
    DO point = 1, point_count
       CALL gmsh_l%model%getValue(0, point_tags(point), no_parameters, point_coordinates)
       nearest_node = 0
       nearest_distance = HUGE(1.d0)
       DO node = 1, SIZE(node_dimensions)
          IF (node_dimensions(node) .GT. 1) CYCLE
          distance = SQRT(SUM((coordinates(3*node-2:3*node)-point_coordinates(1:3))**2))
          IF (distance .LT. nearest_distance) THEN
             nearest_distance = distance
             nearest_node = node
          ENDIF
       ENDDO
       IF (nearest_node .EQ. 0 .OR. nearest_distance .GT. tolerance) &
          CALL mesh_order_error('CAD endpoint does not match a source mesh vertex')
       node_dimensions(nearest_node) = 0
       node_entities(nearest_node) = point_tags(point)
    ENDDO
  END SUBROUTINE classify_cad_point_nodes

  LOGICAL FUNCTION entity_has_elements(entity_data, entity_count, dimension, tag)
    TYPE(gmsh_entity_mesh_data), INTENT(IN) :: entity_data(:)
    INTEGER, INTENT(IN)                     :: entity_count, dimension, tag
    INTEGER                                 :: entity

    entity_has_elements = .FALSE.
    DO entity = 1, entity_count
       IF (entity_data(entity)%dimension .EQ. dimension .AND. entity_data(entity)%tag .EQ. tag) THEN
          entity_has_elements = .TRUE.
          RETURN
       ENDIF
    ENDDO
  END FUNCTION entity_has_elements

  SUBROUTINE add_source_nodes_to_cad(gmsh_l, node_tags, coordinates, node_dimensions, node_entities)
    TYPE(gmsh_t), INTENT(INOUT)          :: gmsh_l
    INTEGER(c_size_t), INTENT(IN)        :: node_tags(:)
    REAL(c_double), INTENT(IN)           :: coordinates(:)
    INTEGER, INTENT(IN)                  :: node_dimensions(:), node_entities(:)
    INTEGER(c_int), ALLOCATABLE          :: cad_entities(:,:)
    INTEGER(c_size_t), ALLOCATABLE       :: entity_node_tags(:)
    REAL(c_double), ALLOCATABLE          :: entity_coordinates(:), parameters(:)
    INTEGER                              :: dimension, entity, tag, count_nodes, node, local_node, added_nodes

    added_nodes = 0
    DO dimension = 0, 2
       CALL gmsh_l%model%getEntities(cad_entities, dim=dimension)
       DO entity = 1, SIZE(cad_entities,2)
          tag = INT(cad_entities(2,entity))
          count_nodes = COUNT(node_dimensions .EQ. dimension .AND. node_entities .EQ. tag)
          IF (count_nodes .EQ. 0) CYCLE
          ALLOCATE(entity_node_tags(count_nodes), entity_coordinates(3*count_nodes))
          local_node = 0
          DO node = 1, SIZE(node_tags)
             IF (node_dimensions(node) .NE. dimension .OR. node_entities(node) .NE. tag) CYCLE
             local_node = local_node + 1
             entity_node_tags(local_node) = node_tags(node)
             entity_coordinates(3*local_node-2:3*local_node) = coordinates(3*node-2:3*node)
          ENDDO

          IF (dimension .EQ. 0) THEN
             CALL gmsh_l%model%mesh%addNodes(dimension, tag, entity_node_tags, entity_coordinates)
          ELSE
             CALL gmsh_l%model%getParametrization(dimension, tag, entity_coordinates, parameters)
             CALL gmsh_l%model%mesh%addNodes(dimension, tag, entity_node_tags, entity_coordinates, &
                  parametricCoord=parameters)
             DEALLOCATE(parameters)
          ENDIF
          added_nodes = added_nodes + count_nodes
          DEALLOCATE(entity_node_tags, entity_coordinates)
       ENDDO
    ENDDO
    IF (added_nodes .NE. SIZE(node_tags)) CALL mesh_order_error('source mesh and CAD entity tags do not match')
  END SUBROUTINE add_source_nodes_to_cad

  SUBROUTINE add_source_elements_to_cad(gmsh_l, entity_data, entity_count)
    TYPE(gmsh_t), INTENT(INOUT)             :: gmsh_l
    TYPE(gmsh_entity_mesh_data), INTENT(IN) :: entity_data(:)
    INTEGER, INTENT(IN)                     :: entity_count
    INTEGER                                 :: entity

    DO entity = 1, entity_count
       CALL gmsh_l%model%mesh%addElementsByType(entity_data(entity)%tag, entity_data(entity)%element_type, &
            entity_data(entity)%element_tags, entity_data(entity)%node_tags)
    ENDDO
  END SUBROUTINE add_source_elements_to_cad

  SUBROUTINE mesh_order_error(message)
    CHARACTER(*), INTENT(IN) :: message

    WRITE(*,*) 'Unable to increase mesh order on the CAD geometry: ', TRIM(message)
    ERROR STOP 1
  END SUBROUTINE mesh_order_error

  SUBROUTINE extract_mesh_name_from_fullpath_woext(mesh_name, mesh_name_npne)
    CHARACTER(1024), INTENT(IN)             :: mesh_name
    CHARACTER(1024), INTENT(OUT)            :: mesh_name_npne
    INTEGER                                 :: i, start

    i = LEN(mesh_name)
    start = -1

    DO
       IF(i-2 .EQ. 0) THEN
          WRITE(*,*) "GMSH file input not found, check input sintax."
          STOP
       ENDIF

       ! ! get the index at the dot of .msh
       ! IF((mesh_name(i-2:i-2) .eq. 'm') .and. (mesh_name(i-1:i-1) .eq. 's') .and. (mesh_name(i:i) .eq. 'h')) THEN
       !   end = i-4
       ! ENDIF
       ! get the index at the first slash reading from right to left
       IF(mesh_name(i:i) .EQ. '/') THEN
          start = i+1
          EXIT
       ENDIF
       i = i - 1
    ENDDO

    mesh_name_npne = TRIM(ADJUSTL(mesh_name(start:)))

  ENDSUBROUTINE extract_mesh_name_from_fullpath_woext

  PURE SUBROUTINE unique_1D(list_in, list_out)
    !! From a 1D array of integers list_in extracts the list of unique occurences of values
    !integer, dimension(:), intent(in) :: list_in
    INTEGER, DIMENSION(:), INTENT(in) :: list_in
    !! The list of integers to work on
    INTEGER, DIMENSION(:), ALLOCATABLE, INTENT(OUT) :: list_out
    !! The list in output, with a single occurence of each value in list in

    INTEGER, DIMENSION(SIZE(list_in)) :: list_in_sorted
    INTEGER :: nlist, n_unique, i

    nlist = SIZE(list_in)

    ! Copy list_in and sort it
    list_in_sorted = list_in
    CALL quicksort_int(list_in_sorted)

    ! The number of jumps in this list gives the number of unique values
    n_unique = COUNT((list_in_sorted(2:nlist)-list_in_sorted(1:nlist-1)) .GT. 0) + 1
    ALLOCATE(list_out(n_unique))

    ! Now loop in the sorted list and each time a jump is found,
    n_unique = 1
    list_out(1) = list_in_sorted(1)
    DO i = 2, nlist
       IF (list_in_sorted(i).NE.list_in_sorted(i-1)) THEN
          n_unique = n_unique + 1
          list_out(n_unique) = list_in_sorted(i)
       ENDIF
    ENDDO

  END SUBROUTINE unique_1D

  PURE RECURSIVE SUBROUTINE quicksort_int(a)
    !! quicksort.f -*-f90-*-
    !! Author: t-nissie, some tweaks by 1AdAstra1
    !! License: GPLv3
    !! Gist: https://gist.github.com/t-nissie/479f0f16966925fa29ea
    INTEGER, DIMENSION(:), INTENT(inout) :: a
    INTEGER ::  x, t
    INTEGER :: first, last
    INTEGER i, j

    first = 1

    last = SIZE(a, 1)
    x = a( (first+last) / 2 )
    i = first
    j = last

    DO
       DO WHILE (a(i) < x)
          i=i+1
       ENDDO
       DO WHILE (x < a(j))
          j=j-1
       ENDDO
       IF (i .GE. j) EXIT
       t = a(i);  a(i) = a(j);  a(j) = t
       i=i+1
       j=j-1
    ENDDO

    IF (first < i - 1) CALL quicksort_int(a(first : i - 1))
    IF (j + 1 < last)  CALL quicksort_int(a(j + 1 : last))

  ENDSUBROUTINE quicksort_int

  PURE SUBROUTINE unique_stable(arrayin, uniqueArr)
    INTEGER, DIMENSION(:), INTENT(IN) :: arrayin
    INTEGER, DIMENSION(:), ALLOCATABLE, INTENT(OUT) :: uniqueArr
    INTEGER, DIMENSION(SIZE(arrayin)) :: indices
    LOGICAL, DIMENSION(SIZE(arrayin)) :: isUnique
    INTEGER :: i, j, nUnique


    nUnique = 0
    isUnique = .TRUE.
    indices = 0

    ! Loop through the original array to find unique elements
    DO i = 1, SIZE(arrayin)
       IF (isUnique(i)) THEN
          nUnique = nUnique + 1
          indices(nUnique) = i
          DO j = i + 1, SIZE(arrayin)
             IF (arrayin(j) == arrayin(i)) THEN
                isUnique(j) = .FALSE.
             END IF
          END DO
       END IF
    END DO

    ! Allocate the unique array and populate it in the original order
    ALLOCATE(uniqueArr(nUnique))
    DO i = 1, nUnique
       uniqueArr(i) = arrayin(indices(i))
    END DO

  ENDSUBROUTINE unique_stable


  SUBROUTINE gmsh_create_from_widths(width,vertices_coordinates,connectivity,boundary_faces,p_order,status,shape)
      REAL*8, INTENT(IN) :: width(:)
      REAL*8, TARGET, INTENT(IN) :: vertices_coordinates(:,:)
      INTEGER, INTENT(IN) :: connectivity(:,:),boundary_faces(:,:),p_order
      REAL*8, OPTIONAL, INTENT(IN) :: shape(:,:)
      TYPE(solver_status_t), INTENT(OUT) :: status
      TYPE(gmsh_t) :: gm
      REAL*8 :: origin(2)
      REAL*8, ALLOCATABLE, TARGET :: local_xy(:,:), circular_xy(:,:)
      REAL*8, POINTER :: coordinates(:,:), geometry_xy(:,:)
      LOGICAL :: use_bamg

      use_bamg = PRESENT(shape)
      ! The circular CAD and its sizing field use local coordinates (R-R0,Z).
      geometry_xy => vertices_coordinates
      IF (switch%axisym .AND. switch%testcase >= 60 .AND. switch%testcase < 80) THEN
         circular_xy = vertices_coordinates
         circular_xy(:,1) = circular_xy(:,1) - geom%R0
         geometry_xy => circular_xy
      ENDIF
      CALL open_remesh_geometry(gm,use_bamg,geometry_xy,width,boundary_faces,origin)
      coordinates => geometry_xy
      IF (ANY(origin/=0.d0)) THEN
         ALLOCATE(local_xy(SIZE(geometry_xy,1),2))
         local_xy(:,1) = geometry_xy(:,1)-origin(1)
         local_xy(:,2) = geometry_xy(:,2)-origin(2)
         coordinates => local_xy
      ENDIF
      CALL set_meshing_options(gm,use_bamg)
      CALL set_background_view(gm,geometry_xy,connectivity,width,origin,shape)
      CALL generate_candidate(gm,p_order,adapt%max_elements,adapt%max_boundary_repairs,status,coordinates,boundary_faces)
      IF (status%outcome == solve_success) CALL export_adaptive_candidate(gm,origin,p_order,status)
      CALL gm%finalize()
  END SUBROUTINE gmsh_create_from_widths

  SUBROUTINE export_adaptive_candidate(gm,origin,degree,status)
      TYPE(gmsh_t), INTENT(IN) :: gm
      REAL*8, INTENT(IN) :: origin(2)
      INTEGER, INTENT(IN) :: degree
      TYPE(solver_status_t), INTENT(INOUT) :: status
      CHARACTER(*), PARAMETER :: pending="./res/temp_field_pending.msh", candidate="./res/temp.msh"
      INTEGER :: io_status, unit

      IF (ANY(origin/=0.d0)) CALL gm%model%mesh%affineTransform( &
           [1.d0,0.d0,0.d0,origin(1), 0.d0,1.d0,0.d0,origin(2), 0.d0,0.d0,1.d0,0.d0])
      CALL gm%option%setNumber('Mesh.MshFileVersion',2.2d0)
      IF (.NOT.input%field_direction_from_element_flux) THEN
         CALL gm%write(candidate)
         RETURN
      ENDIF

      CALL gm%write(pending,io_status)
      IF (io_status == 0) CALL check_adaptive_field(pending,degree,gm%model%mesh%getElementType('Triangle',degree), &
           gm%model%mesh%getElementType('Line',degree),adapt%mesh_size_min,adapt%max_elements,status)
      IF (io_status == 0 .AND. status%outcome == solve_success) CALL RENAME(pending,candidate,io_status)
      IF (io_status /= 0) status = solver_status_t(solve_retry,io_status,'Could not write the adaptive magnetic mesh candidate')
      IF (status%outcome == solve_success) RETURN

      OPEN(NEWUNIT=unit,FILE=pending,STATUS='old',IOSTAT=io_status)
      IF (io_status == 0) CLOSE(unit,STATUS='delete')
  END SUBROUTINE export_adaptive_candidate

  SUBROUTINE open_remesh_geometry(gm,use_bamg,x,width,faces,origin)
      TYPE(gmsh_t), INTENT(IN) :: gm
      LOGICAL, INTENT(IN) :: use_bamg
      REAL*8, INTENT(IN) :: x(:,:),width(:)
      INTEGER, INTENT(IN) :: faces(:,:)
      REAL*8, INTENT(OUT) :: origin(2)
      INTEGER, ALLOCATABLE :: entities(:,:)
      INTEGER :: ierr

      CALL gm%initialize(readConfigFiles=.NOT.use_bamg)
      CALL gm%option%setNumber('General.Verbosity',2.d0)
      CALL gm%model%add('geo')
      CALL gm%merge(adapt%geometry_path)

      origin = 0.d0
      IF (.NOT.use_bamg) RETURN
      IF (gm%model%geo%getMaxTag(2)<=0) RETURN
      origin = boundary_metric_origin(x,width,faces)
      IF (ALL(origin==0.d0)) RETURN
      ! Include embedded curves and points in the same translation as the wall.
      CALL gm%model%getEntities(entities)
      CALL gm%model%geo%translate(entities,-origin(1),-origin(2),0.d0,ierr)
      IF (ierr==0) THEN
         CALL gm%model%geo%synchronize()
      ELSE
         ! A mixed-kernel model cannot be translated entirely by the built-in kernel.
         CALL gm%clear()
         CALL gm%open(adapt%geometry_path)
         origin = 0.d0
      ENDIF
  END SUBROUTINE open_remesh_geometry

  PURE FUNCTION boundary_metric_origin(x,width,faces) RESULT(origin)
      REAL*8, INTENT(IN) :: x(:,:),width(:)
      INTEGER, INTENT(IN) :: faces(:,:)
      REAL*8 :: origin(2),weights(2),total_weight
      INTEGER :: edge,ends(2)

      ! Minimize squared boundary-coordinate magnitudes in units of local target width.
      origin = 0.d0
      total_weight = 0.d0
      DO edge=1,SIZE(faces,1)
         ends = faces(edge,[1,SIZE(faces,2)])
         weights = 1.d0/width(ends)**2
         origin = origin+MATMUL(weights,x(ends,:))
         total_weight = total_weight+SUM(weights)
      ENDDO
      origin = origin/total_weight
  END FUNCTION boundary_metric_origin

  SUBROUTINE set_meshing_options(gm,aligned)
      TYPE(gmsh_t), INTENT(IN) :: gm
      LOGICAL, INTENT(IN) :: aligned
      CALL gm%option%setNumber('General.NumThreads',1.d0)
      CALL gm%option%setNumber('Mesh.MeshSizeMin',adapt%mesh_size_min)
      CALL gm%option%setNumber('Mesh.MeshSizeMax',adapt%mesh_size_max)
      CALL gm%option%setNumber('Mesh.MeshSizeExtendFromBoundary',0.d0)
      CALL gm%option%setNumber('Mesh.MeshSizeFromPoints',0.d0)
      CALL gm%option%setNumber('Mesh.MeshSizeFromCurvature',0.d0)
      CALL gm%option%setNumber('Mesh.MeshSizeFactor',1.d0)
      IF (aligned) THEN
         CALL gm%option%setNumber('Mesh.Algorithm',7.d0)
         CALL gm%option%setNumber('Mesh.AnisoMax',adapt%alignment_max_stretch)
         CALL gm%option%setNumber('Mesh.SmoothRatio',1.3d0)
      ELSE
         CALL gm%option%setNumber('Mesh.Algorithm',5.d0)
      ENDIF
  END SUBROUTINE set_meshing_options

  SUBROUTINE set_background_view(gm,coordinates,triangles,width,origin,shape)
      TYPE(gmsh_t), INTENT(IN) :: gm
      REAL*8, INTENT(IN) :: coordinates(:,:),width(:),origin(2)
      INTEGER, INTENT(IN) :: triangles(:,:)
      REAL*8, OPTIONAL, INTENT(IN) :: shape(:,:) ! Sxx, Sxy, Syy at each vertex
      REAL*8, PARAMETER :: coordinate_quantum = 1.d-11
      REAL*8, ALLOCATABLE :: data(:)
      REAL*8 :: xy(3,2),metric(3)
      INTEGER :: ntri,stride,cell,offset,corner,node,view,field
      CHARACTER(2) :: view_type

      ! Gmsh list data store nine corner coordinates followed by the three vertex values.
      ! Each value is a scalar length (ST) or a 3-by-3 metric (TT).
      ntri = SIZE(triangles,1)
      view_type = MERGE('TT','ST',PRESENT(shape))
      stride = MERGE(36,12,PRESENT(shape))
      ALLOCATE(data(stride*ntri))
      DO cell=1,ntri
         offset = (cell-1)*stride
         xy = coordinate_quantum*ANINT(coordinates(triangles(cell,1:3),1:2)/coordinate_quantum)
         xy(:,1) = xy(:,1)-origin(1)
         xy(:,2) = xy(:,2)-origin(2)
         data(offset+1:offset+9) = [xy(:,1),xy(:,2),0.d0,0.d0,0.d0]
         offset = offset+9
         IF (PRESENT(shape)) THEN
            DO corner=1,3
               node = triangles(cell,corner)
               metric = shape(:,node)/width(node)**2
               data(offset+1:offset+9) = [metric(1),metric(2),0.d0,metric(2),metric(3),0.d0,0.d0,0.d0,1.d0]
               offset = offset+9
            ENDDO
         ELSE
            data(offset+1:offset+3) = width(triangles(cell,1:3))
         ENDIF
      ENDDO
      view = gm%view%add('h_target')
      CALL gm%view%addListData(view,view_type,ntri,data)
      field = gm%model%mesh%field%add('PostView')
      CALL gm%model%mesh%field%setNumber(field,'ViewIndex',DBLE(gm%view%getIndex(view)))
      CALL gm%model%mesh%field%setAsBackgroundMesh(field)
  END SUBROUTINE set_background_view

   SUBROUTINE save_copy_new_mesh(mesh_name, count_adapt)
      USE in_out, ONLY: copy_file
      CHARACTER(1024), INTENT(IN) :: mesh_name
      INTEGER, INTENT(IN)         :: count_adapt
      CHARACTER(70)               :: count_adapt_char
      CHARACTER(1024)             :: mesh_name_npne,new_mesh_name_npne, buffer

      CALL extract_mesh_name_from_fullpath_woext(mesh_name, mesh_name_npne)

      WRITE(count_adapt_char, *) count_adapt
      new_mesh_name_npne = TRIM(ADJUSTL(mesh_name_npne)) // '_n' // TRIM(ADJUSTL(count_adapt_char))
      
      buffer = "./res/" // TRIM(ADJUSTL(new_mesh_name_npne)) // ".msh"
      IF (MPIvar%glob_id .EQ. 0) THEN
         WRITE (*,*) "Mesh saved as: ", TRIM(ADJUSTL(new_mesh_name_npne))
      ENDIF
      CALL copy_file("./res/temp.msh",buffer)

   END SUBROUTINE save_copy_new_mesh
END MODULE adaptivity_common_module

PROGRAM test_projection_recovery
  USE input_reader, ONLY: read_input
  USE globals, ONLY: adapt, phys, refElPol, utils
  USE MPI_OMP, ONLY: MPIvar
  USE mpi, ONLY: MPI_INIT, MPI_FINALIZE, MPI_COMM_RANK, MPI_COMM_SIZE, MPI_COMM_WORLD
  USE reference_element, ONLY: create_reference_element
  USE adaptivity_projection_module, ONLY: mesh_transfer_t
  IMPLICIT NONE
  TYPE(mesh_transfer_t) :: transfer
  INTEGER, ALLOCATABLE :: connectivity(:,:)
  REAL*8, ALLOCATABLE :: old_coordinates(:,:), new_coordinates(:,:), u_old(:), u_new(:), q_old(:), q_new(:)
  REAL*8, ALLOCATABLE :: expected(:)
  REAL*8 :: gap
  INTEGER :: ierr, degree, nodes, node
  CHARACTER(LEN=64) :: argument

  CALL get_command_argument(1,argument)
  IF (argument == 'input') THEN
     MPIvar%glob_id = 0
     MPIvar%glob_size = 1
     CALL read_input()
     WRITE(*,'(A,1X,ES24.16)') 'PROJECTION_RECOVERY_RATIO', adapt%projection_recovery_distance_ratio
     STOP
  ENDIF
  IF (argument /= 'default') READ(argument,*) adapt%projection_recovery_distance_ratio
  CALL get_command_argument(2,argument)
  READ(argument,*) gap
  CALL get_command_argument(3,argument)
  READ(argument,*) degree
  CALL MPI_INIT(ierr)
  CALL MPI_COMM_RANK(MPI_COMM_WORLD,MPIvar%glob_id,ierr)
  CALL MPI_COMM_SIZE(MPI_COMM_WORLD,MPIvar%glob_size,ierr)
  CALL create_reference_element(refElPol,2,degree,verbose=0)
  utils%printint = 0
  utils%timing = .FALSE.
  phys%neq = 1
  nodes = refElPol%Nnodes2D
  ALLOCATE(connectivity(1,nodes),old_coordinates(nodes,2),new_coordinates(nodes,2))
  ALLOCATE(u_old(nodes),u_new(nodes),q_old(2*nodes),q_new(2*nodes),expected(nodes))
  connectivity(1,:) = [(node,node=1,nodes)]

  ! An anisotropic triangle: shortest corner edge is 1, longest exceeds 4.
  ! The new triangle has its base gap units outside the old lower edge.
  old_coordinates(:,1) = 0.5d0*(refElPol%coord2d(:,1)+1.d0)
  old_coordinates(:,2) = 2.d0*(refElPol%coord2d(:,2)+1.d0)
  new_coordinates(:,1) = 0.25d0+0.25d0*old_coordinates(:,1)
  new_coordinates(:,2) = 0.25d0*old_coordinates(:,2)-gap
  u_old = 2.d0+old_coordinates(:,1)+3.d0*old_coordinates(:,2)
  expected = 2.d0+new_coordinates(:,1)+3.d0*MAX(0.d0,new_coordinates(:,2))
  q_old(1::2) = 7.d0
  q_old(2::2) = 11.d0
  CALL transfer%build(connectivity,old_coordinates,connectivity,new_coordinates)
  CALL transfer%apply(u_old,u_new,q_old,q_new)
  IF (MAXVAL(ABS(u_new-expected)) > 1.d-7) ERROR STOP 'Incorrect closest-point interpolation'
  IF (MAXVAL(ABS(q_new(1::2)-7.d0)) > 1.d-7 .OR. &
      MAXVAL(ABS(q_new(2::2)-11.d0)) > 1.d-7) ERROR STOP 'Gradient transfer changed'
  CALL transfer%clear()
  CALL check_dg_parent_side()
  CALL check_extruded_transfer()
  IF (degree == 8 .AND. gap == 0.d0) CALL check_large_strided_transfer()
  IF (MPIvar%glob_id == 0) WRITE(*,'(A)') 'PROJECTION_RECOVERY_PASS'
  CALL MPI_FINALIZE(ierr)
CONTAINS
  SUBROUTINE check_dg_parent_side()
    REAL*8 :: coordinates(2*nodes,2), donor(2*nodes), projected(2*nodes), targets(2*nodes,2)
    INTEGER :: cells(2,nodes), local_node
    cells(1,:) = [(local_node,local_node=1,nodes)]
    cells(2,:) = nodes+cells(1,:)
    coordinates(:nodes,:) = old_coordinates
    coordinates(nodes+1:,1) = 1.d0-old_coordinates(:,1)
    coordinates(nodes+1:,2) = 4.d0-old_coordinates(:,2)
    donor(:nodes) = 1.d0
    donor(nodes+1:) = 3.d0
    targets = coordinates
    ! Shrink the second triangle toward its first diagonal vertex. Its edge
    ! nodes are shared geometrically, but retain the second parent's DG value.
    targets(nodes+1:,:) = .5d0*(coordinates(nodes+1:,:)+SPREAD(coordinates(nodes+2,:),1,nodes))
    CALL transfer%build(cells,coordinates,cells,targets,[1,2])
    CALL transfer%apply(donor,projected)
    IF (ANY(projected(:nodes) /= donor(:nodes))) ERROR STOP 'Unchanged donor values differ'
    IF (MAXVAL(ABS(projected(nodes+1:)-3.d0)) > 1.d-10) ERROR STOP 'Shared-face node used the wrong checkpoint parent'
  END SUBROUTINE

  SUBROUTINE check_extruded_transfer()
    INTEGER, PARAMETER :: equations=2, directions=3, toroidal_nodes=3, sectors=2
    INTEGER, PARAMETER :: old_cells=2, new_cells=3
    INTEGER :: old_connectivity(old_cells,nodes), new_connectivity(new_cells,nodes)
    INTEGER, PARAMETER :: parents(new_cells) = [1,1,2]
    REAL*8 :: old_xy(nodes*old_cells,2), new_xy(nodes*new_cells,2)
    REAL*8 :: old_u(equations,nodes,toroidal_nodes,old_cells,sectors)
    REAL*8 :: old_q(directions,equations,nodes,toroidal_nodes,old_cells,sectors)
    REAL*8 :: new_u(equations*nodes*toroidal_nodes*new_cells*sectors), new_q(directions*SIZE(new_u))
    REAL*8 :: expected_u(equations,nodes,toroidal_nodes,new_cells,sectors)
    REAL*8 :: expected_q(directions,equations,nodes,toroidal_nodes,new_cells,sectors)
    INTEGER :: cell, local_node

    phys%neq = equations
    DO cell=1,old_cells
       old_connectivity(cell,:) = [(local_node+(cell-1)*nodes,local_node=1,nodes)]
       old_xy(old_connectivity(cell,:),:) = old_coordinates + 2.d0*(cell-1)
    ENDDO
    DO cell=1,new_cells
       new_connectivity(cell,:) = [(local_node+(cell-1)*nodes,local_node=1,nodes)]
       ! Move each target into the interior of its parent, with a different cell count.
       new_xy(new_connectivity(cell,:),:) = 0.2d0*old_coordinates + 0.1d0*cell + 2.d0*(parents(cell)-1)
    ENDDO
    CALL sample_extruded_fields(old_connectivity,old_xy,[1,2],old_u,old_q)
    CALL sample_extruded_fields(new_connectivity,new_xy,parents,expected_u,expected_q)
    CALL transfer%build(old_connectivity,old_xy,new_connectivity,new_xy,parents,[toroidal_nodes,sectors])
    CALL transfer%apply(RESHAPE(old_u,[SIZE(old_u)]),new_u,RESHAPE(old_q,[SIZE(old_q)]),new_q)
    IF (MAXVAL(ABS(new_u-RESHAPE(expected_u,[SIZE(new_u)]))) > 1.d-8) ERROR STOP 'Extruded state was mixed across planes'
    IF (MAXVAL(ABS(new_q-RESHAPE(expected_q,[SIZE(new_q)]))) > 1.d-8) ERROR STOP 'Extruded gradient was mixed across planes'
  END SUBROUTINE check_extruded_transfer
  SUBROUTINE check_large_strided_transfer()
    ! The replicated donor gradients alone occupy over 6 MiB at P8.
    ! A second contiguous packing of both gradient arrays exceeds an 8 MiB stack.
    INTEGER, PARAMETER :: cells_count=2000, equations=5, directions=2
    INTEGER, ALLOCATABLE :: cells(:,:), parents(:)
    REAL*8, ALLOCATABLE :: coordinates(:,:), donor(:), projected(:), gradients(:), projected_gradients(:)
    INTEGER :: cell, local_node, offset, i, state_size, gradient_size

    phys%neq = equations
    ALLOCATE(cells(cells_count,nodes), parents(cells_count), coordinates(cells_count*nodes,2))
    DO cell=1,cells_count
       offset = (cell-1)*nodes
       cells(cell,:) = [(offset+local_node,local_node=1,nodes)]
       coordinates(cells(cell,:),:) = old_coordinates + 2.d0*(cell-1)
       parents(cell) = cell
    ENDDO
    state_size = cells_count*nodes*equations
    gradient_size = directions*state_size
    ALLOCATE(donor(state_size), projected(state_size))
    ALLOCATE(gradients(2*gradient_size), projected_gradients(2*gradient_size))
    DO i=1,state_size
       donor(i) = REAL(MOD(i,101),8)
    ENDDO
    gradients = -1.d0
    projected_gradients = -1.d0
    DO i=1,gradient_size
       gradients(2*i-1) = REAL(MOD(i,127),8)
    ENDDO

    CALL transfer%build(cells,coordinates,cells,coordinates,parents)
    CALL transfer%apply(donor,projected,gradients(1::2),projected_gradients(1::2))
    IF (ANY(projected /= donor)) ERROR STOP 'Large state transfer changed exact parent values'
    IF (ANY(projected_gradients /= gradients)) ERROR STOP 'Large strided gradient transfer changed values or padding'
  END SUBROUTINE check_large_strided_transfer

  SUBROUTINE sample_extruded_fields(connectivity,xy,parents,u,q)
    INTEGER, INTENT(IN) :: connectivity(:,:), parents(:)
    REAL*8, INTENT(IN) :: xy(:,:)
    REAL*8, INTENT(OUT) :: u(:,:,:,:,:), q(:,:,:,:,:,:)
    INTEGER :: cell, node, sector, plane, equation, direction
    REAL*8 :: offset
    DO sector=1,SIZE(u,5)
       DO cell=1,SIZE(u,4)
          DO plane=1,SIZE(u,3)
             DO node=1,SIZE(u,2)
                offset = 100.d0*sector + 20.d0*plane + 5.d0*parents(cell) + SUM(xy(connectivity(cell,node),:))
                DO equation=1,SIZE(u,1)
                   u(equation,node,plane,cell,sector) = offset + equation
                   q(:,equation,node,plane,cell,sector) = [(offset-4*equation-direction,direction=1,SIZE(q,1))]
                ENDDO
             ENDDO
          ENDDO
       ENDDO
    ENDDO
  END SUBROUTINE sample_extruded_fields
END PROGRAM test_projection_recovery

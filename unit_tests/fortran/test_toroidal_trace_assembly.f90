PROGRAM test_toroidal_trace_assembly
  USE hdg_assembly_module, ONLY: HDG_assembly
  USE globals, ONLY: elMat, MatK, Mesh, numer, phys, refElPol, refElTor, rhs, utils
#ifdef PARALL
  USE MPI_OMP, ONLY: MPIvar
#endif
  IMPLICIT NONE

  INTEGER, PARAMETER :: elements = 2, faces = 5, faces_per_element = 3
  INTEGER, PARAMETER :: poloidal_nodes = 3, lateral_nodes = 4
#ifdef TEMPERATURE
  INTEGER, PARAMETER :: neq = 4
#else
  INTEGER, PARAMETER :: neq = 2
#endif
  INTEGER, PARAMETER :: poloidal_block = poloidal_nodes*neq, lateral_block = lateral_nodes*neq
  INTEGER, PARAMETER :: trace_size = 2*poloidal_block + faces_per_element*lateral_block
  INTEGER, PARAMETER :: volume_size = 2*poloidal_nodes*neq
  INTEGER :: sectors

  utils%timing = .FALSE.
  phys%Neq = neq
  Mesh%Ndim = 2
  Mesh%Nelems = elements
  Mesh%Nfaces = faces
  Mesh%Nintfaces = 1
  Mesh%Nextfaces = 4
  refElPol%Nfaces = faces_per_element
  refElPol%Nnodes2D = poloidal_nodes
  refElPol%Nnodes1D = 2
  refElTor%Nnodes1D = 2

  ! Two P1 triangles with a shared edge (face 1) and deliberately unordered local face IDs.
  ALLOCATE(Mesh%F(elements, faces_per_element), Mesh%Fdir(elements, faces_per_element))
  ALLOCATE(Mesh%intfaces(1, 5), Mesh%extfaces(4, 2))
  Mesh%F(1, :) = [4, 1, 2]
  Mesh%F(2, :) = [5, 3, 1]
  Mesh%intfaces(1, :) = [1, 2, 2, 3, 0]
  Mesh%extfaces(:, 1) = [1, 2, 1, 2]
  Mesh%extfaces(:, 2) = [3, 2, 1, 1]
#ifdef PARALL
  MPIvar%ntor = 1
  MPIvar%itor = 1
  Mesh%Nel_glob = elements
  Mesh%Nfa_glob = faces
  Mesh%nghostelems = 0
  Mesh%nghostfaces = 0
  ALLOCATE(Mesh%ghostelems(elements), Mesh%ghostfaces(faces), SOURCE=0)
  ALLOCATE(Mesh%loc2glob_el(elements), Mesh%loc2glob_fa(faces))
  Mesh%loc2glob_el = [1, 2]
  Mesh%loc2glob_fa = [1, 2, 3, 4, 5]
#endif

  DO sectors = 1, 4
     CALL check_assembly(sectors, .FALSE.)
     CALL check_assembly(sectors, .TRUE.)
  END DO
  PRINT '(A,I0)', '3D trace CSR matches direct assembly for one to four periodic sectors, equations = ', neq

CONTAINS

  SUBROUTINE check_assembly(sectors, strong_dirichlet)
    INTEGER, INTENT(IN) :: sectors
    LOGICAL, INTENT(IN) :: strong_dirichlet
    INTEGER :: i, j, k, row, column, previous_column, sector, element, element_3d, face, offset
    INTEGER :: first, last, sector_stride, total_unknowns, trace_ids(trace_size)
    REAL*8, ALLOCATABLE :: expected(:, :), actual(:, :), expected_rhs(:)

    numer%ntor = sectors
    Mesh%Fdir = .FALSE.
    Mesh%Fdir(2, 1) = strong_dirichlet
    Mesh%Ndir = COUNT(Mesh%Fdir)
    Mesh%ukf = Mesh%Nfaces - Mesh%Ndir
#ifdef PARALL
    Mesh%Ndir_glob = Mesh%Ndir
#endif
    sector_stride = elements*poloidal_block + Mesh%ukf*lateral_block
    total_unknowns = sectors*sector_stride
    ALLOCATE(expected(total_unknowns, total_unknowns), actual(total_unknowns, total_unknowns), &
             expected_rhs(total_unknowns), SOURCE=0d0)
    ALLOCATE(elMat%Alq(trace_size, 3*volume_size, elements*sectors), &
             elMat%Alu(trace_size, volume_size, elements*sectors), &
             elMat%LL(3*volume_size, trace_size, elements*sectors), &
             elMat%UU(volume_size, trace_size, elements*sectors), &
             elMat%L0(3*volume_size, elements*sectors), elMat%U0(volume_size, elements*sectors), SOURCE=0d0)
    ALLOCATE(elMat%ALL(trace_size, trace_size, elements*sectors), elMat%fh(trace_size, elements*sectors))

    DO sector = 1, sectors
       DO element = 1, elements
          element_3d = (sector - 1)*elements + element
          offset = (sector - 1)*sector_stride + (element - 1)*poloidal_block
          trace_ids(:poloidal_block) = [(offset + i, i=1, poloidal_block)]
          DO face = 1, faces_per_element
             first = poloidal_block + (face - 1)*lateral_block + 1
             last = first + lateral_block - 1
             trace_ids(first:last) = 0
             IF (Mesh%Fdir(element, face)) CYCLE
             offset = (sector - 1)*sector_stride + elements*poloidal_block + (Mesh%F(element, face) - 1)*lateral_block
             trace_ids(first:last) = [(offset + i, i=1, lateral_block)]
          END DO
          offset = MOD(sector, sectors)*sector_stride + (element - 1)*poloidal_block
          trace_ids(trace_size - poloidal_block + 1:) = [(offset + i, i=1, poloidal_block)]

          DO i = 1, trace_size
             elMat%fh(i, element_3d) = 100*element_3d + i
             DO j = 1, trace_size
                elMat%ALL(i, j, element_3d) = 10000*element_3d + 100*i + j
             END DO
          END DO
          ! Scatter dense elemental contributions directly by global trace ID.
          DO i = 1, trace_size
             row = trace_ids(i)
             IF (row == 0) CYCLE
             expected_rhs(row) = expected_rhs(row) + elMat%fh(i, element_3d)
             DO j = 1, trace_size
                column = trace_ids(j)
                IF (column == 0) CYCLE
                expected(row, column) = expected(row, column) + elMat%ALL(i, j, element_3d)
             END DO
          END DO
       END DO
    END DO

    CALL HDG_assembly()
    IF (MatK%n /= total_unknowns .OR. rhs%n /= total_unknowns) ERROR STOP 'wrong number of trace rows'
    IF (MatK%nnz /= COUNT(expected /= 0d0)) ERROR STOP 'wrong number of trace entries'
    IF (MatK%rowptr(1) /= 1 .OR. MatK%rowptr(total_unknowns + 1) /= MatK%nnz + 1) &
         ERROR STOP 'wrong CSR row pointer range'
    DO row = 1, total_unknowns
       IF (MatK%rowptr(row) >= MatK%rowptr(row + 1)) ERROR STOP 'missing trace row'
       previous_column = 0
       DO k = MatK%rowptr(row), MatK%rowptr(row + 1) - 1
          column = MatK%cols(k)
          IF (column <= previous_column .OR. column > total_unknowns) THEN
             PRINT *, 'Invalid trace column. sectors, strong boundary, row, column', sectors, strong_dirichlet, row, column
             ERROR STOP 'CSR trace columns must be valid and strictly increasing'
          ENDIF
          actual(row, column) = MatK%vals(k)
          previous_column = column
       END DO
    END DO
    IF (ANY(actual /= expected)) ERROR STOP 'wrong assembled trace matrix'
    IF (ANY(rhs%vals /= expected_rhs)) ERROR STOP 'wrong assembled trace right-hand side'
    IF (ANY(MatK%loc2glob /= [(i, i=1, total_unknowns)])) ERROR STOP 'wrong trace row IDs'
    IF (ANY(rhs%loc2glob /= MatK%loc2glob)) ERROR STOP 'right-hand side row IDs differ from matrix row IDs'
    DEALLOCATE(elMat%Alq, elMat%Alu, elMat%LL, elMat%UU, elMat%L0, elMat%U0, elMat%ALL, elMat%fh)
  END SUBROUTINE check_assembly

END PROGRAM test_toroidal_trace_assembly

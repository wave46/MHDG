PROGRAM test_toroidal_gradient
  USE element_solution_module, ONLY: compute_element_solution
  USE globals, ONLY: elMat, Mesh, numer, phys, refElPol, refElTor, sol, utils
  USE MPI_OMP, ONLY: MPIvar
  IMPLICIT NONE

  INTEGER, PARAMETER :: sectors = 2, poloidal_nodes = 3, poloidal_faces = 3, lateral_nodes = 4
  INTEGER, PARAMETER :: element_nodes = 2*poloidal_nodes
  INTEGER, PARAMETER :: element_trace_nodes = 2*poloidal_nodes + poloidal_faces*lateral_nodes
  INTEGER, PARAMETER :: global_trace_nodes = sectors*(poloidal_nodes + poloidal_faces*lateral_nodes)
#ifdef TEMPERATURE
  INTEGER, PARAMETER :: neq = 4
#else
  INTEGER, PARAMETER :: neq = 2
#endif
  INTEGER :: sector, first, last, trial

  utils%timing = .FALSE.
  phys%Neq = neq
  numer%ntor = sectors
  MPIvar%ntor = 1

  ! One P1 triangle extruded over two periodic P1 toroidal sectors.
  Mesh%Nelems = 1
  Mesh%Nfaces = poloidal_faces
  Mesh%Ndir = 0
  ALLOCATE(Mesh%F(1, poloidal_faces))
  Mesh%F(1, :) = [1, 2, 3]
  refElPol%Nfaces = poloidal_faces
  refElPol%Nnodes2D = poloidal_nodes
  refElPol%Nnodes1D = 2
  refElTor%Nnodes1D = 2
  refElTor%Nnodes3D = element_nodes
  refElTor%Nfl = lateral_nodes
  refElTor%Nft = element_trace_nodes

  ALLOCATE(sol%u(neq*element_nodes*sectors), sol%q(3*neq*element_nodes*sectors))
  ALLOCATE(sol%u_tilde(neq*global_trace_nodes), SOURCE=3d0)
  ALLOCATE(elMat%UU(neq*element_nodes, neq*element_trace_nodes, sectors), SOURCE=0d0)
  ALLOCATE(elMat%U0(neq*element_nodes, sectors), SOURCE=0d0)
  ALLOCATE(elMat%LL(3*neq*element_nodes, neq*element_trace_nodes, sectors), SOURCE=0d0)
  ALLOCATE(elMat%L0(3*neq*element_nodes, sectors))
  DO sector = 1, sectors
     elMat%LL(:, 1, sector) = sector
     elMat%L0(:, sector) = 2*sector
  END DO

  ! Distinct matrices and offsets expose reuse of the first sector's gradient.
  DO trial = 1, 50
     sol%q = -1d0
     CALL compute_element_solution()
     DO sector = 1, sectors
        first = 3*neq*element_nodes*(sector - 1) + 1
        last = 3*neq*element_nodes*sector
        IF (ANY(sol%q(first:last) /= 5*sector)) ERROR STOP 'wrong recovered gradient in toroidal sector'
     END DO
  END DO

  PRINT '(A,I0)', 'Two-sector gradient recovery passed, equations = ', neq
END PROGRAM test_toroidal_gradient

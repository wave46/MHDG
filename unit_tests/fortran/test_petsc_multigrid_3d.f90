PROGRAM test_petsc_multigrid_3d
#include "petsc/finclude/petsc.h"
  USE petsc
  USE globals, ONLY: Mesh, phys, switch, numer, refElPol, refElTor, free_reference_element_pol
  USE MPI_OMP, ONLY: MPIvar
  USE reference_element, ONLY: create_reference_element
  USE solve_petsc, ONLY: PETSC_STRUC, create_trace_transfers_3d
  IMPLICIT NONE

  INTEGER, PARAMETER :: equations = 2, sectors = 2
  PetscInt, PARAMETER :: fine_end = 6*equations, fine_lateral = 9*equations
  PetscInt, PARAMETER :: coarse_end = 3*equations, coarse_lateral = 4*equations
  PetscInt, PARAMETER :: fine_sector = fine_end + fine_lateral, coarse_sector = coarse_end + coarse_lateral
  PetscInt, PARAMETER :: zero = 0, determine = PETSC_DETERMINE
  REAL*8, PARAMETER :: endpoints(2) = [-1.d0,1.d0]
  REAL*8, PARAMETER :: coarse_triangle(3,2) = RESHAPE([-1.d0,1.d0,-1.d0, -1.d0,-1.d0,1.d0], [3,2])
  TYPE(PETSC_STRUC) :: system
  Mat :: prolongation, restriction
  Vec :: coarse, fine, expected_fine, round_trip
  PetscReal :: error
  PetscInt :: global_entity, offset, local_offset, row
  PetscErrorCode :: ierr
  INTEGER :: sector

  CALL PetscInitialize(PETSC_NULL_CHARACTER, ierr); CHKERRA(ierr)
  CALL MPI_Comm_size(PETSC_COMM_WORLD, MPIvar%glob_size, ierr); CHKERRA(ierr)
  CALL MPI_Comm_rank(PETSC_COMM_WORLD, MPIvar%glob_id, ierr); CHKERRA(ierr)
#ifndef PARALL
  IF (MPIvar%glob_size /= 1) ERROR STOP 'Use a parallel build for the multi-rank 3D trace test'
#endif

  phys%Neq = equations
  switch%axisym = .TRUE.
  numer%ntor = sectors
  Mesh%elemType = 0
  CALL create_reference_element(refElPol, 2, 2, verbose=0)
  CALL create_reference_element(refElTor, 1, 2, verbose=0)

  ! One owned triangle and one owned unknown lateral face per rank. A second
  ! lateral face is prescribed. Ghost slots deliberately have invalid geometry.
  Mesh%Nelems = 1
  Mesh%ukf = 1
  Mesh%Nintfaces = 0
  global_entity = MOD(MPIvar%glob_id+1, MPIvar%glob_size)
#ifdef PARALL
  IF (MPIvar%glob_size > 1) THEN
     Mesh%Nelems = 2
     Mesh%ukf = 2
  ENDIF
  Mesh%Nel_glob = MPIvar%glob_size
  Mesh%Nfa_glob = 2*MPIvar%glob_size
  Mesh%Ndir_glob = MPIvar%glob_size
  ALLOCATE(Mesh%ghostelems(Mesh%Nelems), Mesh%ghostfaces(Mesh%ukf+1), SOURCE=0)
  IF (MPIvar%glob_size > 1) THEN
     Mesh%ghostelems(1) = 1
     Mesh%ghostfaces(1) = 1
  ENDIF
  ALLOCATE(Mesh%loc2glob_el(Mesh%Nelems), Mesh%loc2glob_fa(Mesh%ukf+1), SOURCE=0)
  Mesh%loc2glob_el(Mesh%Nelems) = global_entity + 1
  Mesh%loc2glob_fa(Mesh%ukf) = global_entity + 1
#endif
  Mesh%Nextfaces = Mesh%ukf + 1
  Mesh%Nfaces = Mesh%Nextfaces
  ALLOCATE(Mesh%T(Mesh%Nelems,6), Mesh%extfaces(Mesh%Nextfaces,2), SOURCE=0)
  ALLOCATE(Mesh%X(6,2))
  Mesh%T(Mesh%Nelems,:) = [1,2,3,4,5,6]
  Mesh%extfaces(Mesh%ukf,:) = [Mesh%Nelems,1]
  Mesh%X(:,1) = 1.5d0 + 0.25d0*refElPol%coord2d(:,1)
  Mesh%X(:,2) = 0.3d0*refElPol%coord2d(:,2)
  Mesh%X(4,2) = Mesh%X(4,2) + 0.02d0

  system%n = sectors*fine_sector
  ALLOCATE(system%loc2glob(system%n))
  DO sector = 0, sectors-1
     local_offset = sector*fine_sector
     offset = sector*MPIvar%glob_size*fine_sector
     system%loc2glob(local_offset+1:local_offset+fine_end) = offset + global_entity*fine_end + [(row,row=1,fine_end)]
     system%loc2glob(local_offset+fine_end+1:local_offset+fine_sector) = &
          offset + MPIvar%glob_size*fine_end + global_entity*fine_lateral + [(row,row=1,fine_lateral)]
  END DO
  CALL MatCreateAIJ(PETSC_COMM_WORLD, system%n, system%n, determine, determine, zero, &
       PETSC_NULL_INTEGER_ARRAY, zero, PETSC_NULL_INTEGER_ARRAY, system%matK, ierr); CHKERRA(ierr)
  CALL create_trace_transfers_3d(system, prolongation, restriction, 0)
  CALL MatCreateVecs(prolongation, coarse, fine, ierr); CHKERRA(ierr)
  CALL VecDuplicate(fine, expected_fine, ierr); CHKERRA(ierr)
  CALL VecDuplicate(coarse, round_trip, ierr); CHKERRA(ierr)
  CALL fill_trace(coarse, coarse_end, coarse_lateral, coarse_triangle, endpoints, endpoints)
  CALL fill_trace(expected_fine, fine_end, fine_lateral, refElPol%coord2d, refElPol%coord1d, refElTor%coord1d)

  CALL MatMult(prolongation, coarse, fine, ierr); CHKERRA(ierr)
  CALL VecAXPY(fine, -1.d0, expected_fine, ierr); CHKERRA(ierr)
  CALL VecNorm(fine, NORM_INFINITY, error, ierr); CHKERRA(ierr)
  IF (error > 1.d-12) ERROR STOP 'Incorrect 3D end or lateral trace interpolation'
  CALL MatMult(restriction, expected_fine, round_trip, ierr); CHKERRA(ierr)
  CALL VecAXPY(round_trip, -1.d0, coarse, ierr); CHKERRA(ierr)
  CALL VecNorm(round_trip, NORM_INFINITY, error, ierr); CHKERRA(ierr)
  IF (error > 1.d-12) ERROR STOP '3D restriction changed a coarse trace'

  CALL VecDestroy(coarse, ierr); CHKERRA(ierr)
  CALL VecDestroy(fine, ierr); CHKERRA(ierr)
  CALL VecDestroy(expected_fine, ierr); CHKERRA(ierr)
  CALL VecDestroy(round_trip, ierr); CHKERRA(ierr)
  CALL MatDestroy(prolongation, ierr); CHKERRA(ierr)
  CALL MatDestroy(restriction, ierr); CHKERRA(ierr)
  ! Repeat the 1 -> 2 transfer as the inner pair of a P4 hierarchy. The
  ! geometry still uses its P4 nodes and the original quadrature.
  CALL free_reference_element_pol(refElPol)
  CALL free_reference_element_pol(refElTor)
  CALL create_reference_element(refElPol, 2, 4, verbose=0)
  CALL create_reference_element(refElTor, 1, 4, verbose=0)
  DEALLOCATE(Mesh%T, Mesh%X)
  ALLOCATE(Mesh%T(Mesh%Nelems,15), SOURCE=0)
  ALLOCATE(Mesh%X(15,2))
  Mesh%T(Mesh%Nelems,:) = [(row,row=1,15)]
  Mesh%X(:,1) = 1.5d0 + 0.25d0*refElPol%coord2d(:,1)
  Mesh%X(:,2) = 0.3d0*refElPol%coord2d(:,2)
  Mesh%X(4,2) = Mesh%X(4,2) + 0.002d0
  CALL create_trace_transfers_3d(system, prolongation, restriction, 1)
  CALL MatCreateVecs(prolongation, coarse, fine, ierr); CHKERRA(ierr)
  CALL VecDuplicate(coarse, round_trip, ierr); CHKERRA(ierr)
  CALL fill_trace(coarse, coarse_end, coarse_lateral, coarse_triangle, endpoints, endpoints)
  CALL MatMult(prolongation, coarse, fine, ierr); CHKERRA(ierr)
  CALL MatMult(restriction, fine, round_trip, ierr); CHKERRA(ierr)
  CALL VecAXPY(round_trip, -1.d0, coarse, ierr); CHKERRA(ierr)
  CALL VecNorm(round_trip, NORM_INFINITY, error, ierr); CHKERRA(ierr)
  IF (error > 1.d-12) ERROR STOP 'Inner 3D transfer changed a coarse trace'
  CALL VecDestroy(coarse, ierr); CHKERRA(ierr)
  CALL VecDestroy(fine, ierr); CHKERRA(ierr)
  CALL VecDestroy(round_trip, ierr); CHKERRA(ierr)
  CALL MatDestroy(prolongation, ierr); CHKERRA(ierr)
  CALL MatDestroy(restriction, ierr); CHKERRA(ierr)
  CALL MatDestroy(system%matK, ierr); CHKERRA(ierr)
  IF (MPIvar%glob_id == 0) PRINT '(A,I0,A)', 'PETSc 3D multigrid trace transfers on ', MPIvar%glob_size, ' rank(s): PASS'
  CALL PetscFinalize(ierr); CHKERRA(ierr)

CONTAINS

  SUBROUTINE fill_trace(vector, end_size, lateral_size, triangle, edge, angle)
    Vec, INTENT(INOUT) :: vector
    PetscInt, INTENT(IN) :: end_size, lateral_size
    REAL*8, INTENT(IN) :: triangle(:,:), edge(:), angle(:)
    PetscScalar :: end_data(equations,SIZE(triangle,1))
    PetscScalar :: side_data(equations,SIZE(edge),SIZE(angle))
    PetscInt :: start, toroidal_element, index, component, node

    DO toroidal_element = 0, sectors-1
       start = toroidal_element * MPIvar%glob_size * (end_size+lateral_size)
       DO component = 1, equations
          end_data(component,:) = component + global_entity + 3*toroidal_element + 0.2d0*triangle(:,1) + 0.3d0*triangle(:,2)
          DO node = 1, SIZE(angle)
             side_data(component,:,node) = component + global_entity + 5*toroidal_element + 0.4d0*edge + 0.7d0*angle(node)
          END DO
       END DO
       CALL VecSetValues(vector, end_size, start + global_entity*end_size + [(index,index=0,end_size-1)], &
            RESHAPE(end_data,[end_size]), INSERT_VALUES, ierr); CHKERRA(ierr)
       start = start + MPIvar%glob_size * end_size + global_entity*lateral_size
       CALL VecSetValues(vector, lateral_size, start + [(index,index=0,lateral_size-1)], &
            RESHAPE(side_data,[lateral_size]), INSERT_VALUES, ierr); CHKERRA(ierr)
    END DO
    CALL VecAssemblyBegin(vector, ierr); CHKERRA(ierr)
    CALL VecAssemblyEnd(vector, ierr); CHKERRA(ierr)
  END SUBROUTINE fill_trace
END PROGRAM test_petsc_multigrid_3d

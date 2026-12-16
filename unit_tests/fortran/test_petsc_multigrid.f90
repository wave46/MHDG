PROGRAM test_petsc_multigrid
#include "petsc/finclude/petsc.h"
  USE petsc
  USE globals, ONLY: Mesh, phys, switch, refElPol
  USE MPI_OMP, ONLY: MPIvar
  USE reference_element, ONLY: feketeNodes1D, compute_shape_functions_1d
  USE solve_petsc, ONLY: PETSC_STRUC, create_trace_transfers_2d
  IMPLICIT NONE

  TYPE(PETSC_STRUC) :: system
  Mat :: prolongation, restriction
  Vec :: coarse, fine, restricted
  PetscErrorCode :: ierr
  PetscInt :: row, owned_face, coarse_offset, fine_offset
  PetscInt, PARAMETER :: coarse_size = 4, fine_size = 6, zero = 0, determine = PETSC_DETERMINE
  PetscInt, PARAMETER :: coarse_rows(*) = [0,1,2,3], fine_rows(*) = [0,1,2,3,4,5]
  PetscScalar, PARAMETER :: coarse_values(*) = [3.d0, 1.d0, 3.d0, 5.d0]
  PetscScalar, PARAMETER :: fine_values(*) = [3.d0, 1.d0, 3.d0, 3.d0, 3.d0, 5.d0]
  PetscScalar :: fine_result(fine_size), coarse_result(coarse_size)

  CALL PetscInitialize(PETSC_NULL_CHARACTER, ierr); CHKERRA(ierr)
  CALL MPI_Comm_size(PETSC_COMM_WORLD, MPIvar%glob_size, ierr); CHKERRA(ierr)
  CALL MPI_Comm_rank(PETSC_COMM_WORLD, MPIvar%glob_id, ierr); CHKERRA(ierr)
#ifndef PARALL
  IF (MPIvar%glob_size /= 1) ERROR STOP 'Use a parallel build for the multi-rank trace test'
#endif

  ! Curved axisymmetric edge with two interleaved equations and a prescribed second face.
  phys%Neq = 2
  switch%axisym = .TRUE.
  Mesh%Nintfaces = 0
  Mesh%Nextfaces = 2
  Mesh%Nfaces = 2
  Mesh%ukf = 1
#ifdef PARALL
  ! Put a ghost before the owned face so its slot cannot index the packed CSR.
  IF (MPIvar%glob_size > 1) THEN
     Mesh%Nextfaces = 3
     Mesh%Nfaces = 3
     Mesh%ukf = 2
  END IF
  ALLOCATE(Mesh%ghostfaces(Mesh%Nfaces), SOURCE=0)
  IF (MPIvar%glob_size > 1) Mesh%ghostfaces(1) = 1
#endif
  ALLOCATE(Mesh%extfaces(Mesh%Nextfaces,2), Mesh%T(1,3), Mesh%X(3,2), refElPol%Face_nodes(1,3))
  Mesh%extfaces = 0
  Mesh%extfaces(Mesh%ukf,:) = [1,1]
  Mesh%T(1,:) = [1,2,3]
  Mesh%X(:,1) = [1.d0, 1.5d0, 2.d0]
  Mesh%X(:,2) = [0.d0, 0.1d0, 0.d0]
  refElPol%Face_nodes(1,:) = [1,2,3]
  refElPol%Ndeg = 2
  refElPol%Nfacenodes = 3
  refElPol%NGauss1D = 4
  CALL feketeNodes1D(refElPol)
  CALL compute_shape_functions_1d(refElPol)

  system%n = fine_size
  ALLOCATE(system%loc2glob(fine_size))
  ! Rotate ownership so the solver's face owner inserts into another PETSc rank's rows.
  owned_face = MOD(MPIvar%glob_id + 1, MPIvar%glob_size)
  system%loc2glob = owned_face*fine_size + [(row, row=1,fine_size)]
  CALL MatCreateAIJ(PETSC_COMM_WORLD, fine_size, fine_size, determine, determine, zero, &
       PETSC_NULL_INTEGER_ARRAY, zero, PETSC_NULL_INTEGER_ARRAY, system%matK, ierr)
  CHKERRA(ierr)
  CALL create_trace_transfers_2d(system, prolongation, restriction, 0)
  CALL MatCreateVecs(prolongation, coarse, fine, ierr); CHKERRA(ierr)
  CALL VecDuplicate(coarse, restricted, ierr); CHKERRA(ierr)
  coarse_offset = MPIvar%glob_id*coarse_size
  fine_offset = MPIvar%glob_id*fine_size
  CALL VecSetValues(coarse, coarse_size, coarse_offset+coarse_rows, &
       coarse_values+MPIvar%glob_id, INSERT_VALUES, ierr); CHKERRA(ierr)
  CALL VecAssemblyBegin(coarse, ierr); CHKERRA(ierr)
  CALL VecAssemblyEnd(coarse, ierr); CHKERRA(ierr)
  CALL MatMult(prolongation, coarse, fine, ierr); CHKERRA(ierr)
  CALL VecGetValues(fine, fine_size, fine_offset+fine_rows, fine_result, ierr); CHKERRA(ierr)
  IF (MAXVAL(ABS(fine_result - fine_values - MPIvar%glob_id)) > 1.d-13) ERROR STOP 'Incorrect trace interpolation'
  CALL MatMult(restriction, fine, restricted, ierr); CHKERRA(ierr)
  CALL VecGetValues(restricted, coarse_size, coarse_offset+coarse_rows, coarse_result, ierr); CHKERRA(ierr)
  IF (MAXVAL(ABS(coarse_result - coarse_values - MPIvar%glob_id)) > 1.d-13) ERROR STOP 'Restriction changed a coarse trace'

  CALL VecDestroy(coarse, ierr); CHKERRA(ierr)
  CALL VecDestroy(fine, ierr); CHKERRA(ierr)
  CALL VecDestroy(restricted, ierr); CHKERRA(ierr)
  CALL MatDestroy(prolongation, ierr); CHKERRA(ierr)
  CALL MatDestroy(restriction, ierr); CHKERRA(ierr)
  CALL MatDestroy(system%matK, ierr); CHKERRA(ierr)
  CALL PetscFinalize(ierr); CHKERRA(ierr)
  IF (MPIvar%glob_id == 0) PRINT '(A,I0,A)', 'PETSc 2D multigrid trace transfers on ', MPIvar%glob_size, ' rank(s): PASS'
END PROGRAM test_petsc_multigrid

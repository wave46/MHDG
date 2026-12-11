PROGRAM test_petsc_coo
#include "petsc/finclude/petsc.h"
  USE petsc
  USE globals, ONLY: lssolver, matK, rhs
  USE MPI_OMP, ONLY: MPIvar
  USE solve_petsc, ONLY: matPETSC, init_mat_PETSC, preallocate_matrix_PETSC, build_mat_PETSC, terminate_PETSC
  IMPLICIT NONE

  Mat :: reference(2)
  PetscErrorCode :: ierr
  INTEGER :: generation, update

  CALL PetscInitialize(PETSC_NULL_CHARACTER, ierr); CHKERRA(ierr)
  CALL MPI_Comm_rank(PETSC_COMM_WORLD, MPIvar%glob_id, ierr); CHKERRA(ierr)
  CALL MPI_Comm_size(PETSC_COMM_WORLD, MPIvar%glob_size, ierr); CHKERRA(ierr)
  lssolver%timing = .FALSE.

  DO generation = 1, 2
     CALL set_pattern(generation)
     CALL assemble_updates(.FALSE.)
     CALL assemble_updates(.TRUE.)
     DO update = 1, SIZE(reference)
        CALL MatDestroy(reference(update), ierr); CHKERRA(ierr)
     END DO
     DEALLOCATE(matK%rowptr, matK%cols, matK%loc2glob, matK%vals, rhs%vals)
  END DO

  IF (MPIvar%glob_id == 0) WRITE (*, '(A)') 'PETSc COO updates and pattern rebuild: PASS'
  CALL PetscFinalize(ierr); CHKERRA(ierr)

CONTAINS

  SUBROUTINE set_pattern(generation)
    INTEGER, INTENT(IN) :: generation
    INTEGER :: offset, last_column, row

    matK%n = generation + 2
    matK%nnz = 4
    ! Rotate row ownership so a two-rank run also assembles off-process rows.
    offset = MOD(MPIvar%glob_id + 1, MPIvar%glob_size)*matK%n
    last_column = matK%n*MPIvar%glob_size
    ALLOCATE(matK%rowptr(matK%n + 1), matK%cols(matK%nnz), matK%loc2glob(matK%n), &
         matK%vals(matK%nnz), rhs%vals(matK%n))
    matK%loc2glob = [(offset + row, row=1,matK%n)]
    rhs%vals = 0.d0
    IF (generation == 1) THEN
       ! Unsorted columns, a repeated coordinate and an empty row.
       matK%rowptr = [1, 4, 4, 5]
       matK%cols = [last_column, offset + 1, offset + 1, offset + 3]
    ELSE
       matK%rowptr = [1, 2, 4, 5, 5]
       matK%cols = [offset + 1, last_column, offset + 2, offset + 3]
    ENDIF
  END SUBROUTINE set_pattern

  SUBROUTINE assemble_updates(use_coo)
    LOGICAL, INTENT(IN) :: use_coo
    PetscBool :: equal
    INTEGER :: update

    lssolver%coo_assembly = use_coo
    matK%start = .TRUE.
    matK%vals = [3.d0, 4.d0, 5.d0, 6.d0]
    CALL init_mat_PETSC(matPETSC)
    CALL preallocate_matrix_PETSC(matPETSC)
    matK%start = .FALSE.

    DO update = 1, SIZE(reference)
       IF (update == 2) THEN
          matK%vals = [-2.d0, 8.d0, 0.d0, 9.d0]
          CALL init_mat_PETSC(matPETSC)
       ENDIF
       CALL build_mat_PETSC(matPETSC)
       IF (use_coo) THEN
          CALL MatEqual(matPETSC%matK, reference(update), equal, ierr); CHKERRA(ierr)
          IF (.NOT. equal) ERROR STOP 'COO matrix differs from row-wise insertion'
       ELSE
          CALL MatDuplicate(matPETSC%matK, MAT_COPY_VALUES, reference(update), ierr); CHKERRA(ierr)
       ENDIF
    END DO
    CALL terminate_PETSC()
  END SUBROUTINE assemble_updates

END PROGRAM test_petsc_coo

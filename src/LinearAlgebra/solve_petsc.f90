MODULE solve_petsc
#include "petsc/finclude/petsc.h"
#if PETSC_VERSION_LT(3,23,0)
! Older Fortran interfaces use the F90 suffix for pointer-array access.
#define VecGetArrayRead VecGetArrayReadF90
#define VecRestoreArrayRead VecRestoreArrayReadF90
#define VecGetArray VecGetArrayF90
#define VecRestoreArray VecRestoreArrayF90
#endif
  USE matrices_types
  USE types
  USE globals
  USE petsc
  USE initialization
  USE, INTRINSIC :: ISO_C_BINDING, ONLY: C_PTR, C_NULL_PTR, C_PTRDIFF_T, C_INT, C_INT32_T, C_INT64_T
  IMPLICIT NONE

  PRIVATE :: mat_set_preallocation_coo_c, preallocate_matrix_coo_PETSC
#ifndef TOR3D
  PRIVATE :: setup_polynomial_multigrid, set_multigrid_smoother_lu, create_trace_transfer_matrix
#endif

  ! Some PETSc versions expose this routine only through the C interface.
  INTERFACE
     FUNCTION mat_set_preallocation_coo_c(matrix, count, rows, columns) &
          BIND(C, NAME='MatSetPreallocationCOO') RESULT(ierr)
       IMPORT :: C_PTR, C_PTRDIFF_T, C_INT, C_INT32_T, C_INT64_T
       TYPE(C_PTR), VALUE :: matrix
       INTEGER(C_PTRDIFF_T), VALUE :: count
       PetscInt, INTENT(INOUT) :: rows(*), columns(*)
       INTEGER(C_INT) :: ierr
     END FUNCTION mat_set_preallocation_coo_c
  END INTERFACE


  TYPE PETSC_STRUC ! A type to store structures for the PETSC library
     Mat                                :: matK          ! sparse matrix for PSBLAS
     KSP                                :: ksp           ! solver
     PC                                 :: pc            ! preconditioner
     Vec                                :: solPETSC_vec      ! solution
     Vec                                :: rhs_vec           ! right hand side
     PetscInt                           :: n, nnz        ! matrix n and number of non-zeros
     PetscInt, DIMENSION(:), POINTER    :: rowptr => NULL()
     PetscInt, DIMENSION(:), POINTER    :: loc2glob => NULL()
     PetscInt, DIMENSION(:), POINTER    :: cols => NULL()
     PetscScalar, DIMENSION(:), POINTER :: vals_matK => NULL()
     PetscScalar, DIMENSION(:), POINTER :: vals_rhs => NULL()
     PetscScalar                        :: residue   ! UNPRECONDTIONED residue norm of the linear system
     PetscInt                           :: its      ! Previous number of iterations
     INTEGER                            :: convergedReason ! collective numeric code for MHDG status handling

  END TYPE PETSC_STRUC

  TYPE(PETSC_STRUC) :: matPETSC


CONTAINS

  !***********************************************
  ! Initialization of matrix
  ! Part specific to PETSc
  !***********************************************
  SUBROUTINE init_mat_PETSC(matPETSC)
    USE petsc

    TYPE(PETSC_STRUC)     :: matPETSC
    PetscErrorCode        :: ierr
    REAL*8                :: tps, tpe
    INTEGER               :: cks, clock_rate, cke

    cks = 0
    cke = 0

    IF (lssolver%timing) THEN
       CALL cpu_TIME(tps)
       CALL system_CLOCK(cks, clock_rate)
    ENDIF

    ! Link the PETSC instance with the CSR matrix storage
    IF (ASSOCIATED(matPETSC%rowptr)) THEN
       DEALLOCATE (matPETSC%rowptr)
    ENDIF
    IF (ASSOCIATED(matPETSC%loc2glob)) THEN
       DEALLOCATE (matPETSC%loc2glob)
    ENDIF
    IF (ASSOCIATED(matPETSC%cols)) THEN
       DEALLOCATE (matPETSC%cols)
    ENDIF
    IF (ASSOCIATED(matPETSC%vals_matK)) THEN
       DEALLOCATE (matPETSC%vals_matK)
    ENDIF
    IF (ASSOCIATED(matPETSC%vals_rhs)) THEN
       DEALLOCATE (matPETSC%vals_rhs)
    ENDIF

    matPETSC%n = matK%n
    matPETSC%nnz = matK%nnz
    ALLOCATE (matPETSC%rowptr(matPETSC%n + 1))
    ALLOCATE (matPETSC%loc2glob(matPETSC%n))
    ALLOCATE (matPETSC%cols(matPETSC%nnz))
    ALLOCATE (matPETSC%vals_matK(matPETSC%nnz))
    ALLOCATE (matPETSC%vals_rhs(matPETSC%n))
    matPETSC%rowptr    = matK%rowptr
    matPETSC%cols      = matK%cols
    matPETSC%vals_matK = matK%vals
    matPETSC%loc2glob  = matK%loc2glob
    matPETSC%vals_rhs  = rhs%vals


    IF (matK%start) THEN
       matPETSC%residue   = 0
       matPETSC%its       = 0
#ifdef PARALL
       ! create matrix and set it up
       CALL MatCreate(MPI_COMM_WORLD,matPETSC%matK , ierr)
       CALL MatSetType(matPETSC%matK, MATMPIAIJ, ierr)
       CALL MatSetSizes(matPETSC%matK, matPETSC%n,matPETSC%n, PETSC_DETERMINE,PETSC_DETERMINE,ierr);
       CALL MatSetUp(matPETSC%matK, ierr)

       ! create rhs and solution vector
       CALL MatCreateVecs(matPETSC%matK, matPETSC%rhs_vec, matPETSC%solPETSC_vec, ierr)
       CALL VecAssemblyBegin(matPETSC%rhs_vec,ierr)
       CALL VecAssemblyEnd(matPETSC%rhs_vec,ierr)
       CALL VecAssemblyBegin(matPETSC%solPETSC_vec,ierr)
       CALL VecAssemblyEnd(matPETSC%solPETSC_vec,ierr)

#else
       ! create matrix and set it up
       CALL MatCreate(MPI_COMM_WORLD,matPETSC%matK , ierr)
       CALL MatSetType(matPETSC%matK, MATSEQAIJ, ierr)
       CALL MatSetSizes(matPETSC%matK, matPETSC%n,matPETSC%n, matPETSC%n,matPETSC%n,ierr);
       CALL MatSetUp(matPETSC%matK, ierr)

       ! Create solution vector / initial guess also
       CALL MatCreateVecs(matPETSC%matK, matPETSC%rhs_vec, matPETSC%solPETSC_vec, ierr)
       CALL VecAssemblyBegin(matPETSC%rhs_vec,ierr)
       CALL VecAssemblyEnd(matPETSC%rhs_vec,ierr)
       CALL VecAssemblyBegin(matPETSC%solPETSC_vec,ierr)
       CALL VecAssemblyEnd(matPETSC%solPETSC_vec,ierr)
#endif
       ! create the ksp instance
       CALL KSPCreate(PETSC_COMM_WORLD, matPETSC%ksp, ierr);
    ENDIF

    IF (lssolver%timing) THEN
       CALL cpu_TIME(tpe)
       CALL system_CLOCK(cke, clock_rate)
       timing%rlstime1 = timing%rlstime1 + (cke - cks)/REAL(clock_rate)
       timing%clstime1 = timing%clstime1 + tpe - tps
    END IF
  END SUBROUTINE init_mat_PETSC


  SUBROUTINE preallocate_matrix_PETSC(matPETSC)
    TYPE(PETSC_STRUC)      :: matPETSC
    INTEGER, ALLOCATABLE   :: counter_diag(:), counter_offdiag(:), istart_vec(:), iend_vec(:)
    PetscInt               :: istart, iend, r, rr, rrr,  M, N, I, J
    PetscErrorCode         :: ierr

    IF (lssolver%coo_assembly) THEN
       CALL preallocate_matrix_coo_PETSC(matPETSC)
       RETURN
    ENDIF

    ! Get global sizes
    CALL MatGetSize(matPETSC%matK,M,N, ierr)

    ! Get local row ownership of the matrix
    CALL MatGetOwnershipRange(matPETSC%matK, istart, iend, ierr)

    ! allocate diagonal and offdiagonal non-zero counters and a vector containing the beginning and ends!
    ! of the row ownership, per process. Each process owns X rows of the matrix, a slice of matrix.
    ALLOCATE(counter_diag(N))
    ALLOCATE(counter_offdiag(N))
    ALLOCATE(istart_vec(MPIvar%glob_size))
    ALLOCATE(iend_vec(MPIvar%glob_size))

    counter_diag = 0
    counter_offdiag = 0
    istart_vec = 0
    iend_vec = 0
    istart_vec(MPIvar%glob_id+1) = istart
    iend_vec(MPIvar%glob_id+1) = iend

#ifdef PARALL
    CALL MPI_ALLREDUCE(MPI_IN_PLACE,istart_vec,MPIvar%glob_size, MPI_INT, MPI_SUM, MPI_COMM_WORLD, ierr)
    CALL MPI_ALLREDUCE(MPI_IN_PLACE,iend_vec,MPIvar%glob_size, MPI_INT, MPI_SUM, MPI_COMM_WORLD, ierr)
#endif

    ! count non-zero elements
    DO r = 1, matPETSC%n
       DO rr = matPETSC%rowptr(r), (matPETSC%rowptr(r+1)-1)
          I = matPETSC%loc2glob(r)-1;
          J = matPETSC%cols(rr)-1;

          ! Find out on which process' slice I am (when found, exit the loop, rrr will be kept)
          DO rrr = 1, MPIvar%glob_size
             IF(((I+1) .GE. istart_vec(rrr)) .AND. ((I+1) .LE. iend_vec(rrr))) THEN
                EXIT
             ENDIF
          ENDDO

          ! put in or out diagonal (always on diagonal for serial)
          IF((J .GE. istart_vec(rrr)) .AND. (J .LE. iend_vec(rrr)-1)) THEN
             counter_diag(I+1) = counter_diag(I+1) + 1
          ELSE
             counter_offdiag(I+1) = counter_offdiag(I+1) + 1
          ENDIF
       END DO
    END DO

#ifdef PARALL
    CALL MPI_ALLREDUCE(MPI_IN_PLACE,counter_diag,N, MPI_INT, MPI_SUM, MPI_COMM_WORLD, ierr)
    CALL MPI_ALLREDUCE(MPI_IN_PLACE,counter_offdiag,N, MPI_INT, MPI_SUM, MPI_COMM_WORLD, ierr)
    CALL MatMPIAIJSetPreallocation(matPETSC%matK,PETSC_DECIDE,counter_diag(istart+1:iend),PETSC_DECIDE,counter_offdiag(istart+1:iend), ierr); CHKERRA(ierr)
#else
    CALL MatSeqAIJSetPreallocation(matPETSC%matK, PETSC_DECIDE, counter_diag, ierr)
#endif

    DEALLOCATE(counter_diag)
    DEALLOCATE(counter_offdiag)
    DEALLOCATE(istart_vec)
    DEALLOCATE(iend_vec)
  END SUBROUTINE preallocate_matrix_PETSC

  SUBROUTINE preallocate_matrix_coo_PETSC(matPETSC)
    TYPE(PETSC_STRUC), INTENT(INOUT) :: matPETSC
    PetscInt, ALLOCATABLE :: rows(:), columns(:), last_entry(:)
    PetscInt :: global_rows, global_columns, row, first, last, entry, column, previous
    PetscErrorCode :: ierr

    CALL MatGetSize(matPETSC%matK, global_rows, global_columns, ierr); CHKERRA(ierr)
    ALLOCATE(rows(matPETSC%nnz), columns(matPETSC%nnz), last_entry(global_columns))
    columns = matPETSC%cols - 1
    last_entry = 0
    DO row = 1, matPETSC%n
       first = matPETSC%rowptr(row)
       last = matPETSC%rowptr(row + 1) - 1
       rows(first:last) = matPETSC%loc2glob(row) - 1
       DO entry = first, last
          column = matPETSC%cols(entry)
          IF (column < 1 .OR. column > global_columns) CYCLE
          previous = last_entry(column)
          ! Row insertion keeps the last value. COO sums duplicates, so mask earlier entries.
          IF (previous >= first) columns(previous) = -1
          last_entry(column) = entry
       END DO
    END DO
    ierr = mat_set_preallocation_coo_c(TRANSFER(matPETSC%matK%v, C_NULL_PTR), &
         INT(matPETSC%nnz, C_PTRDIFF_T), rows, columns)
    CHKERRA(ierr)
  END SUBROUTINE preallocate_matrix_coo_PETSC

  !***********************************************
  ! From the generic CSR storage, fills the PETSC
  ! instance of the matrix
  !***********************************************
  SUBROUTINE build_mat_PETSC(matPETSC)
    TYPE(PETSC_STRUC)     :: matPETSC
    PetscErrorCode        :: ierr
    PetscInt, PARAMETER   :: one = 1
    PetscInt              :: row, first, last
    PetscInt, ALLOCATABLE :: columns(:)
    REAL*8                :: tps, tpe
    INTEGER               :: cks, clock_rate, cke

    cks = 0
    cke = 0

    IF (lssolver%timing) THEN
       CALL cpu_TIME(tps)
       CALL system_CLOCK(cks, clock_rate)
    ENDIF

    IF (lssolver%coo_assembly) THEN
       CALL MatSetValuesCOO(matPETSC%matK, matPETSC%vals_matK, INSERT_VALUES, ierr); CHKERRA(ierr)
    ELSE
       ! Submit each assembled CSR row in its existing column order.
       columns = matPETSC%cols - 1
       DO row = 1, matPETSC%n
          first = matPETSC%rowptr(row)
          last = matPETSC%rowptr(row + 1) - 1
          IF (last < first) CYCLE
          CALL MatSetValues(matPETSC%matK, one, [matPETSC%loc2glob(row)-1], &
               last-first+1, columns(first:last), matPETSC%vals_matK(first:last), INSERT_VALUES, ierr)
          CHKERRA(ierr)
       END DO
       CALL MatAssemblyBegin(matPETSC%matK,MAT_FINAL_ASSEMBLY, ierr)
       CALL MatAssemblyEnd(matPETSC%matK,MAT_FINAL_ASSEMBLY, ierr)
    ENDIF

    IF (lssolver%timing) THEN
       CALL cpu_TIME(tpe)
       CALL system_CLOCK(cke, clock_rate)
       timing%rlstime2 = timing%rlstime2 + (cke - cks)/REAL(clock_rate)
       timing%clstime2 = timing%clstime2 + tpe - tps
    END IF
  END SUBROUTINE build_mat_PETSC


  SUBROUTINE fill_vec_PETSC(matPETSC)
    TYPE(PETSC_STRUC)     :: matPETSC
    PetscErrorCode        :: ierr
    REAL*8                :: tps, tpe
    INTEGER               :: cks, clock_rate, cke

    cks = 0
    cke = 0

    IF (lssolver%timing) THEN
       CALL cpu_TIME(tps)
       CALL system_CLOCK(cks, clock_rate)
    ENDIF

    ! set values
    CALL VecSetValues(matPETSC%rhs_vec,matPETSC%n, matPETSC%loc2glob-1,rhs%vals, INSERT_VALUES, ierr);

    CALL VecAssemblyBegin(matPETSC%rhs_vec,ierr)
    CALL VecAssemblyEnd(matPETSC%rhs_vec,ierr)


    IF (lssolver%timing) THEN
       CALL cpu_TIME(tpe)
       CALL system_CLOCK(cke, clock_rate)
       timing%rlstime3 = timing%rlstime3 + (cke - cks)/REAL(clock_rate)
       timing%clstime3 = timing%clstime3 + tpe - tps
    END IF
  END SUBROUTINE fill_vec_PETSC


  !***********************************************
  ! Solve problem with PETSC
  !***********************************************
  SUBROUTINE solve_mat_PETSC(matPETSC, ir, error_code)
    TYPE(PETSC_STRUC)     :: matPETSC
    INTEGER, INTENT(IN)   :: ir
    INTEGER, INTENT(OUT)  :: error_code
    INTEGER :: collective_reason
    KSPConvergedReason :: reason
    REAL*8                :: tps, tpe
    INTEGER               :: cks, clock_rate, cke
    !PetscViewer           :: viewer
    !PetscDraw             :: draw
    KSPType               :: ksp_type
    PCType                :: pc_type
    PetscBool             :: factor_available
    PetscViewerAndFormat  :: vf
    PetscErrorCode        :: ierr

    error_code = 0
    cks = 0
    cke = 0

    IF (lssolver%timing) THEN
       CALL cpu_TIME(tps)
       CALL system_CLOCK(cks, clock_rate)
    ENDIF

    ! Build preconditioner based on linear system matrix
    CALL KSPSetOperators(matPETSC%ksp, matPETSC%matK, matPETSC%matK, ierr);

    ! set or not the initial guess to zero
    IF((.NOT. lssolver%igz) .AND. (lssolver%kspmethd .NE. 'KSPPREONLY')) THEN
       CALL KSPSetInitialGuessNonzero(matPETSC%ksp, PETSC_TRUE, ierr)
    ENDIF

    ! set solver and preconditione type from param.txt
    CALL set_ksp_pc_type(ksp_type,pc_type)
    CALL KSPSetType(matPETSC%ksp,ksp_type, ierr);

    ! set the norm type
    IF(lssolver%kspnorm .EQ. 1) THEN
       CALL KSPSetNormType(matPETSC%ksp,KSP_NORM_PRECONDITIONED, ierr)
    ELSEIF(lssolver%kspnorm .EQ. 2) THEN
       CALL KSPSetNormType(matPETSC%ksp,KSP_NORM_UNPRECONDITIONED, ierr)
    ENDIF

    ! set tolerances
    CALL KSPSetTolerances(matPETSC%ksp, lssolver%rtol, lssolver%atol, PETSC_DEFAULT_REAL, lssolver%kspitmax, ierr)

    ! get the preconditioner and set it
    CALL KSPGetPC(matPETSC%ksp, matPETSC%pc, ierr);
    CALL PCSetType(matPETSC%pc, pc_type, ierr);
    CHKERRA(ierr)
    IF (LEN_TRIM(lssolver%petsc_factor_solver) > 0) THEN
       ! Select the requested LU package before PCSetUp; never silently fall back.
       CALL MatGetFactorAvailable(matPETSC%matK, TRIM(lssolver%petsc_factor_solver), &
            MAT_FACTOR_LU, factor_available, ierr)
       CHKERRA(ierr)
       IF (.NOT. factor_available) THEN
          IF (MPIvar%glob_id == 0) PRINT *, 'PETSc LU factorization backend unavailable: ', TRIM(lssolver%petsc_factor_solver)
          CALL MPI_Abort(PETSC_COMM_WORLD, 1, ierr)
       ENDIF
       CALL PCFactorSetMatSolverType(matPETSC%pc, TRIM(lssolver%petsc_factor_solver), ierr)
       CHKERRA(ierr)
    ENDIF
    ! in case of PCMG set the additional info
    SELECT CASE (lssolver%pctype)
    CASE ('PCMG')
#ifndef TOR3D
       IF (lssolver%mglevels == 2) THEN
          CALL setup_polynomial_multigrid(matPETSC)
       ELSE
#endif
          CALL PCMGSetLevels(matPETSC%pc, INT(lssolver%mglevels, KIND=KIND(matPETSC%n)), PETSC_NULL_MPI_COMM, ierr)
          CHKERRA(ierr)
          SELECT CASE (lssolver%mgtypeform)
          CASE (1)
             CALL PCMGSetType(matPETSC%pc, PC_MG_MULTIPLICATIVE, ierr); CHKERRA(ierr)
          CASE (2)
             CALL PCMGSetType(matPETSC%pc, PC_MG_ADDITIVE, ierr); CHKERRA(ierr)
          CASE (3)
             CALL PCMGSetType(matPETSC%pc, PC_MG_FULL, ierr); CHKERRA(ierr)
          CASE (4)
             CALL PCMGSetType(matPETSC%pc, PC_MG_KASKADE, ierr); CHKERRA(ierr)
          END SELECT
#ifndef TOR3D
       ENDIF
#endif
    END SELECT

    ! set preconditioner up
    CALL PCSetUp(matPETSC%pc, ierr);
    CHKERRA(ierr)
    CALL KSPSetUp(matPETSC%ksp, ierr);
    CHKERRA(ierr)
#ifndef TOR3D
    IF (lssolver%pctype == 'PCMG' .AND. lssolver%mglevels == 2) CALL set_multigrid_smoother_lu(matPETSC%pc)
#endif

    ! print out the residue
    IF(lssolver%kspitrace .EQ. 1) THEN
       CALL PetscViewerAndFormatCreate(PETSC_VIEWER_STDOUT_WORLD,PETSC_VIEWER_DEFAULT,vf,ierr)
       CALL KSPMonitorSet(matPETSC%ksp,KSPMonitorTrueResidual,vf,PetscViewerAndFormatDestroy,ierr)
    ENDIF

    ! reuse or not preconditioner
    IF(lssolver%rprecond .EQ. 1) THEN
       CALL KSPSetReusePreconditioner(matPETSC%ksp,PETSC_FALSE,ierr)
    ELSEIF(lssolver%rprecond .EQ. 2) THEN
       IF(MOD(ir-1, lssolver%Nrprecond) .EQ. 0) THEN
          CALL KSPSetReusePreconditioner(matPETSC%ksp,PETSC_FALSE,ierr)
          IF ((MPIvar%glob_id .EQ. 0) .AND. (ir .NE. 1)) THEN
             WRITE(*,*) 'PETSC is re-computing preconditioner'
          ENDIF
       ELSE
          CALL KSPSetReusePreconditioner(matPETSC%ksp,PETSC_TRUE,ierr)
       ENDIF
    ELSEIF(lssolver%rprecond .EQ. 3) THEN
       IF(matPETSC%its .EQ. lssolver%kspitmax) THEN
          CALL KSPSetReusePreconditioner(matPETSC%ksp,PETSC_FALSE,ierr)
          IF (MPIvar%glob_id .EQ. 0) THEN
             WRITE(*,*) 'PETSC is re-computing preconditioner'
          ENDIF
       ELSE
          CALL KSPSetReusePreconditioner(matPETSC%ksp,PETSC_TRUE,ierr)
       ENDIF
    ELSE
       IF (MPIvar%glob_id .EQ. 0) THEN
          WRITE(*,*) 'Wrong choice, value must be between 1, 2 or 3, stopping. '
          STOP
       ENDIF
    ENDIF

    !call KSPView(matPETSC%ksp,PETSC_VIEWER_STDOUT_WORLD, ierr)

    !call PetscViewerDrawOpen(PETSC_COMM_WORLD, PETSC_NULL_CHARACTER, PETSC_NULL_CHARACTER, PETSC_DECIDE, PETSC_DECIDE, PETSC_DECIDE, PETSC_DECIDE, viewer, ierr);
    !call PetscViewerDrawGetDraw(viewer, 0, draw, ierr);
    !call PetscDrawSetSaveFinalImage(draw, 'matrix_plot.ppm', ierr);
    !call MatView(matPETSC%matK, viewer, ierr)


    CALL KSPSolve(matPETSC%ksp, matPETSC%rhs_vec, matPETSC%solPETSC_vec, ierr)
    error_code = ABS(INT(ierr))
    CALL MPI_ALLREDUCE(MPI_IN_PLACE, error_code, 1, MPI_INTEGER, MPI_MAX, MPI_COMM_WORLD, ierr)
    IF (error_code /= 0) RETURN

    CALL KSPGetIterationNumber(matPETSC%ksp,matPETSC%its,ierr); CHKERRA(ierr)
    CALL KSPGetConvergedReason(matPETSC%ksp, reason, ierr); CHKERRA(ierr)
#if PETSC_VERSION_GE(3,23,0)
    ! PETSc 3.23 introduced distinct Fortran derived types for enums.
    collective_reason = reason%v
#else
    collective_reason = INT(reason)
#endif
    CALL MPI_ALLREDUCE(MPI_IN_PLACE, collective_reason, 1, MPI_INTEGER, MPI_MIN, MPI_COMM_WORLD, ierr)
    matPETSC%convergedReason = collective_reason
    IF (collective_reason <= 0) RETURN

    ! compute the unpreconditioned relative residue
    CALL compute_residue

    IF (lssolver%timing) THEN
       CALL cpu_TIME(tpe)
       CALL system_CLOCK(cke, clock_rate)
       timing%rlstime4 = timing%rlstime4 + (cke - cks)/REAL(clock_rate)
       timing%clstime4 = timing%clstime4 + tpe - tps
    END IF
  END SUBROUTINE solve_mat_PETSC

#ifndef TOR3D
  SUBROUTINE setup_polynomial_multigrid(system)
    TYPE(PETSC_STRUC), INTENT(IN) :: system
    KSP :: coarse, smoother
    PC :: coarse_pc, smoother_pc
    Mat :: prolongation, restriction
    PetscInt :: levels
    PetscErrorCode :: ierr

    CALL PCMGGetLevels(system%pc, levels, ierr); CHKERRA(ierr)
    IF (levels > 0) RETURN
    CALL PCMGSetLevels(system%pc, INT(2,KIND=KIND(levels)), PETSC_NULL_MPI_COMM, ierr); CHKERRA(ierr)
    CALL PCMGSetType(system%pc, PC_MG_MULTIPLICATIVE, ierr); CHKERRA(ierr)
    CALL create_trace_transfers_2d(system, prolongation, restriction)
    CALL PCMGSetInterpolation(system%pc, 1, prolongation, ierr); CHKERRA(ierr)
    CALL PCMGSetRestriction(system%pc, 1, restriction, ierr); CHKERRA(ierr)
    CALL MatDestroy(prolongation, ierr); CHKERRA(ierr)
    CALL MatDestroy(restriction, ierr); CHKERRA(ierr)
    CALL PCMGSetGalerkin(system%pc, PC_MG_GALERKIN_BOTH, ierr); CHKERRA(ierr)

    CALL PCMGGetCoarseSolve(system%pc, coarse, ierr); CHKERRA(ierr)
    CALL KSPSetType(coarse, KSPPREONLY, ierr); CHKERRA(ierr)
    CALL KSPGetPC(coarse, coarse_pc, ierr); CHKERRA(ierr)
    CALL PCSetType(coarse_pc, PCLU, ierr); CHKERRA(ierr)
#if defined(PARALL) && defined(PETSC_HAVE_MUMPS)
    CALL PCFactorSetMatSolverType(coarse_pc, MATSOLVERMUMPS, ierr); CHKERRA(ierr)
#endif

    CALL PCMGGetSmoother(system%pc, 1, smoother, ierr); CHKERRA(ierr)
    CALL KSPSetOperators(smoother, system%matK, system%matK, ierr); CHKERRA(ierr)
    CALL KSPSetType(smoother, KSPGMRES, ierr); CHKERRA(ierr)
    CALL KSPSetInitialGuessNonzero(smoother, PETSC_TRUE, ierr); CHKERRA(ierr)
    CALL KSPSetTolerances(smoother, PETSC_DEFAULT_REAL, PETSC_DEFAULT_REAL, PETSC_DEFAULT_REAL, 5, ierr)
    CHKERRA(ierr)
    CALL KSPGetPC(smoother, smoother_pc, ierr); CHKERRA(ierr)
    CALL PCSetType(smoother_pc, PCASM, ierr); CHKERRA(ierr)
    CALL PCASMSetOverlap(smoother_pc, INT(3,KIND=KIND(levels)), ierr); CHKERRA(ierr)
  END SUBROUTINE setup_polynomial_multigrid

  SUBROUTINE set_multigrid_smoother_lu(multigrid)
    PC, INTENT(IN) :: multigrid
    KSP :: smoother
    KSP, POINTER :: subdomain_solvers(:)
    PC :: schwarz, subdomain_pc
    PetscInt :: local_count, first_local
    PetscErrorCode :: ierr
    INTEGER :: block

    ! PETSc creates the Schwarz subdomain solvers during setup.
    NULLIFY(subdomain_solvers)
    CALL PCMGGetSmoother(multigrid, 1, smoother, ierr); CHKERRA(ierr)
    CALL KSPGetPC(smoother, schwarz, ierr); CHKERRA(ierr)
    CALL PCASMGetSubKSP(schwarz, local_count, first_local, subdomain_solvers, ierr); CHKERRA(ierr)
    DO block = 1, local_count
       CALL KSPSetType(subdomain_solvers(block), KSPPREONLY, ierr); CHKERRA(ierr)
       CALL KSPGetPC(subdomain_solvers(block), subdomain_pc, ierr); CHKERRA(ierr)
       CALL PCSetType(subdomain_pc, PCLU, ierr); CHKERRA(ierr)
#if defined(PETSC_HAVE_MUMPS)
       CALL PCFactorSetMatSolverType(subdomain_pc, MATSOLVERMUMPS, ierr); CHKERRA(ierr)
#endif
    END DO
    CALL PCASMRestoreSubKSP(schwarz, local_count, first_local, subdomain_solvers, ierr); CHKERRA(ierr)
  END SUBROUTINE set_multigrid_smoother_lu

  SUBROUTINE create_trace_transfers_2d(system, prolongation, restriction)
    USE reference_element, ONLY: feketeNodes1D, vandermonde_1d, orthopoly1D
    USE LinearAlgebra, ONLY: solve_linear_system
    TYPE(PETSC_STRUC), INTENT(IN) :: system
    Mat, INTENT(OUT) :: prolongation, restriction
    TYPE(Reference_element_type) :: coarse_edge
    INTEGER :: face, element_face(2), fine_nodes, coarse_nodes, gauss_nodes, equations, node, equation
    INTEGER :: owned_faces, owned_face
    PetscInt :: fine_size, coarse_size, fine_offset, coarse_offset
    PetscInt, ALLOCATABLE :: fine_rows(:), coarse_rows(:)
    REAL*8, ALLOCATABLE :: vandermonde(:,:), polynomial(:,:), interpolation(:,:), coarse_basis(:,:)
    REAL*8, ALLOCATABLE :: coordinates(:,:), tangent(:,:), weights(:), weighted_basis(:,:), projection(:,:)
    MatType :: matrix_type
    PetscErrorCode :: ierr

    IF (refElPol%Ndeg < 2) ERROR STOP 'PETSc polynomial multigrid requires a fine order of at least two'
    fine_nodes = refElPol%Nfacenodes
    ! Match revival's first coarsening step.
    coarse_edge%Ndeg = refElPol%Ndeg / 2
    coarse_nodes = coarse_edge%Ndeg + 1
    coarse_edge%Nfacenodes = coarse_nodes
    equations = phys%Neq
    gauss_nodes = refElPol%NGauss1D
    owned_faces = Mesh%ukf
#ifdef PARALL
    owned_faces = owned_faces - COUNT(Mesh%ghostfaces(1:Mesh%ukf) == 1)
#endif
    fine_size = INT(owned_faces, KIND=KIND(fine_size)) * fine_nodes * equations
    coarse_size = INT(owned_faces, KIND=KIND(coarse_size)) * coarse_nodes * equations
    IF (fine_size /= system%n) ERROR STOP 'PETSc multigrid trace size does not match the assembled system'

    CALL feketeNodes1D(coarse_edge)
    ALLOCATE(vandermonde(coarse_nodes,coarse_nodes), polynomial(coarse_nodes,fine_nodes))
    ALLOCATE(interpolation(coarse_nodes,fine_nodes), coarse_basis(gauss_nodes,coarse_nodes))
    CALL vandermonde_1d(vandermonde, coarse_edge)
    DO node = 1, fine_nodes
       CALL orthopoly1D(refElPol%coord1d(node), coarse_edge%Ndeg, polynomial(:,node))
    END DO
    ! The low-order basis is nested in the fine one, so nodal evaluation gives exact prolongation.
    CALL solve_linear_system(TRANSPOSE(vandermonde), polynomial, interpolation)
    coarse_basis = MATMUL(refElPol%N1D, TRANSPOSE(interpolation))
    DEALLOCATE(coarse_edge%coord1d)

    CALL MatGetType(system%matK, matrix_type, ierr); CHKERRA(ierr)
    CALL create_trace_transfer_matrix(prolongation, matrix_type, fine_size, coarse_size, INT(coarse_nodes,KIND=KIND(coarse_size)))
    CALL create_trace_transfer_matrix(restriction, matrix_type, coarse_size, fine_size, INT(fine_nodes,KIND=KIND(fine_size)))
    ALLOCATE(fine_rows(fine_nodes), coarse_rows(coarse_nodes))
    ALLOCATE(coordinates(fine_nodes,2), tangent(gauss_nodes,2), weights(gauss_nodes))
    ALLOCATE(weighted_basis(coarse_nodes,gauss_nodes), projection(coarse_nodes,fine_nodes))

    ! Follow the trace orientation of the first element and assemble only owned, unknown faces.
    owned_face = 0
    DO face = 1, Mesh%ukf
#ifdef PARALL
       IF (Mesh%ghostfaces(face) == 1) CYCLE
#endif
       IF (face <= Mesh%Nintfaces) THEN
          element_face = Mesh%intfaces(face,1:2)
       ELSE
          element_face = Mesh%extfaces(face-Mesh%Nintfaces,1:2)
       END IF
       coordinates = Mesh%X(Mesh%T(element_face(1),refElPol%Face_nodes(element_face(2),:)),:)
       tangent = MATMUL(refElPol%Nxi1D, coordinates)
       weights = refElPol%gauss_weights1D * NORM2(tangent, DIM=2)
       IF (switch%axisym) weights = weights * MATMUL(refElPol%N1D, coordinates(:,1))
       weighted_basis = TRANSPOSE(coarse_basis * SPREAD(weights, 2, coarse_nodes))
       ! L2 restriction weights the face integral by its geometry, including the cylindrical radius.
       CALL solve_linear_system(MATMUL(weighted_basis, coarse_basis), &
            MATMUL(weighted_basis, refElPol%N1D), projection)

       ! The local CSR rows pack owned faces in mesh order. The global trace ID
       ! determines where the block is inserted even if PETSc owns it on another rank.
       fine_offset = system%loc2glob(owned_face*fine_nodes*equations+1) - 1
       coarse_offset = (fine_offset / fine_nodes) * coarse_nodes
       owned_face = owned_face + 1
       DO equation = 1, equations
          fine_rows = fine_offset + [(node*equations+equation-1, node=0,fine_nodes-1)]
          coarse_rows = coarse_offset + [(node*equations+equation-1, node=0,coarse_nodes-1)]
          CALL MatSetValues(prolongation, SIZE(fine_rows,KIND=KIND(fine_size)), fine_rows, &
               SIZE(coarse_rows,KIND=KIND(coarse_size)), coarse_rows, interpolation, INSERT_VALUES, ierr)
          CHKERRA(ierr)
          CALL MatSetValues(restriction, SIZE(coarse_rows,KIND=KIND(coarse_size)), coarse_rows, &
               SIZE(fine_rows,KIND=KIND(fine_size)), fine_rows, TRANSPOSE(projection), INSERT_VALUES, ierr)
          CHKERRA(ierr)
       END DO
    END DO

    CALL MatAssemblyBegin(prolongation, MAT_FINAL_ASSEMBLY, ierr); CHKERRA(ierr)
    CALL MatAssemblyEnd(prolongation, MAT_FINAL_ASSEMBLY, ierr); CHKERRA(ierr)
    CALL MatAssemblyBegin(restriction, MAT_FINAL_ASSEMBLY, ierr); CHKERRA(ierr)
    CALL MatAssemblyEnd(restriction, MAT_FINAL_ASSEMBLY, ierr); CHKERRA(ierr)
    IF (MPIvar%glob_id == 0) &
         PRINT '(A,I0,A,I0)', ' PETSc multigrid trace orders: ', coarse_edge%Ndeg, ' -> ', refElPol%Ndeg
  END SUBROUTINE create_trace_transfers_2d

  SUBROUTINE create_trace_transfer_matrix(matrix, matrix_type, local_rows, local_columns, entries_per_row)
    Mat, INTENT(OUT) :: matrix
    MatType, INTENT(IN) :: matrix_type
    PetscInt, INTENT(IN) :: local_rows, local_columns, entries_per_row
    PetscInt :: diagonal_entries, zero
    PetscErrorCode :: ierr

    zero = 0
    diagonal_entries = MIN(entries_per_row, local_columns)
    CALL MatCreate(PETSC_COMM_WORLD, matrix, ierr); CHKERRA(ierr)
    ! Both ownership ranges are multiples of a face block. Each transfer row
    ! couples to columns of the same face and therefore stays in the diagonal block.
    CALL MatSetSizes(matrix, local_rows, local_columns, PETSC_DETERMINE, PETSC_DETERMINE, ierr); CHKERRA(ierr)
    CALL MatSetType(matrix, matrix_type, ierr); CHKERRA(ierr)
    CALL MatSeqAIJSetPreallocation(matrix, diagonal_entries, PETSC_NULL_INTEGER_ARRAY, ierr); CHKERRA(ierr)
    CALL MatMPIAIJSetPreallocation(matrix, diagonal_entries, PETSC_NULL_INTEGER_ARRAY, &
         zero, PETSC_NULL_INTEGER_ARRAY, ierr); CHKERRA(ierr)
  END SUBROUTINE create_trace_transfer_matrix
#endif

  SUBROUTINE get_petsc_pc_failure(code,mumps_info)
    INTEGER, INTENT(OUT) :: code, mumps_info(2)
    PCFailedReason :: pc_reason
    PetscErrorCode :: ierr
#if defined(PETSC_HAVE_MUMPS)
    Mat :: factor
    PetscInt :: info(2)
#endif

    mumps_info = 0
    CALL PCGetFailedReason(matPETSC%pc,pc_reason,ierr)
    CHKERRA(ierr)
#if PETSC_VERSION_GE(3,23,0)
    code = pc_reason%v
#else
    code = INT(pc_reason)
#endif
#if defined(PETSC_HAVE_MUMPS)
    IF (TRIM(lssolver%petsc_factor_solver) == 'mumps') THEN
       CALL PCFactorGetMatrix(matPETSC%pc,factor,ierr)
       CHKERRA(ierr)
       CALL MatMumpsGetInfog(factor,1,info(1),ierr)
       CHKERRA(ierr)
       CALL MatMumpsGetInfog(factor,2,info(2),ierr)
       CHKERRA(ierr)
       mumps_info = INT(info)
    ENDIF
#endif
  END SUBROUTINE get_petsc_pc_failure

  SUBROUTINE PETSC_retrieve_array(vector, aux_sol, size)
    Vec, INTENT(IN)           :: vector
    INTEGER, INTENT(IN)       :: size
    PetscScalar, INTENT(INOUT)     :: aux_sol(size)
    PetscScalar, POINTER      :: data_array(:)
    PetscErrorCode            :: ierr
    ! copy the vector values into the array
    CALL VecGetArrayRead(vector,data_array,ierr)
    aux_sol = data_array
    CALL VecRestoreArrayRead(vector,data_array,ierr)
  END SUBROUTINE PETSC_retrieve_array

  SUBROUTINE PETSC_set_array(vector, aux_sol, size)
    Vec, INTENT(INOUT)           :: vector
    INTEGER, INTENT(IN)       :: size
    PetscScalar, INTENT(IN)     :: aux_sol(size)
    PetscScalar, POINTER      :: data_array(:)
    PetscErrorCode            :: ierr
    ! copy the vector values into the array
    CALL VecGetArray(vector,data_array,ierr)
    data_array = aux_sol
    CALL VecRestoreArray(vector,data_array,ierr)
  END SUBROUTINE PETSC_set_array


  SUBROUTINE compute_residue
    Vec                       :: true_residue_vec
    PetscReal                 :: alpha=-1
    PetscScalar               :: true_residue, norm
    PetscErrorCode            :: ierr

    CALL MatCreateVecs(matPETSC%matK, true_residue_vec, true_residue_vec, ierr)
    CALL VecScale(matPETSC%rhs_vec, alpha, ierr)
    CALL MatMultAdd(matPETSC%matK, matPETSC%solPETSC_vec,matPETSC%rhs_vec, true_residue_vec, ierr)
    CALL VecScale(matPETSC%rhs_vec, alpha, ierr)
    CALL VecNorm(true_residue_vec, NORM_2, true_residue, ierr)
    CALL VecNorm(matPETSC%rhs_vec, NORM_2, norm, ierr)
    matPETSC%residue = true_residue/norm
    CALL VecDestroy(true_residue_vec, ierr)

  END SUBROUTINE compute_residue

  SUBROUTINE set_ksp_pc_type(ksp_type, pc_type)
    KSPType, INTENT(OUT)       :: ksp_type
    PCType, INTENT(OUT)       :: pc_type

    SELECT CASE (lssolver%kspmethd)
    CASE ('KSPCG')
       ksp_type = KSPCG
    CASE ('KSPBCGS')
       ksp_type = KSPBCGS
    CASE ('KSPGMRES')
       ksp_type = KSPGMRES
    CASE ('KSPFGMRES')
       ksp_type = KSPFGMRES
    CASE ('KSPMINRES')
       ksp_type = KSPMINRES
    CASE ('KSPPREONLY')
       ksp_type = KSPPREONLY
    CASE ('KSPRICHARDSON')
       ksp_type = KSPRICHARDSON
    CASE default
       IF (MPIvar%glob_id .EQ. 0) THEN
          WRITE(*,*) "KSP METHOD NOT IN LIST, add it and recompile"
          STOP
       ENDIF
    END SELECT

    SELECT CASE (lssolver%pctype)
    CASE ('PCNONE')
       pc_type = PCNONE
    CASE ('PCJACOBI')
       pc_type = PCJACOBI
    CASE ('PCSOR')
       pc_type = PCSOR
    CASE ('PCLU')
       pc_type = PCLU
    CASE ('PCILU')
       pc_type = PCILU
    CASE ('PCGAMG')
       pc_type = PCGAMG
    CASE ('PCMG')
       pc_type = PCMG
    CASE default
       IF (MPIvar%glob_id .EQ. 0) THEN
          WRITE(*,*) "PC TYPE NOT IN LIST, add it and recompile"
          STOP
       ENDIF
    END SELECT
  END SUBROUTINE set_ksp_pc_type



  SUBROUTINE terminate_PETSC()
    PetscErrorCode        :: ierr
    IF (ASSOCIATED(matPETSC%rowptr)) THEN
       DEALLOCATE (matPETSC%rowptr)
    ENDIF
    IF (ASSOCIATED(matPETSC%loc2glob)) THEN
       DEALLOCATE (matPETSC%loc2glob)
    ENDIF
    IF (ASSOCIATED(matPETSC%cols)) THEN
       DEALLOCATE (matPETSC%cols)
    ENDIF
    IF (ASSOCIATED(matPETSC%vals_rhs)) THEN
       DEALLOCATE (matPETSC%vals_rhs)
    ENDIF
    IF (ASSOCIATED(matPETSC%vals_matK)) THEN
       DEALLOCATE (matPETSC%vals_matK)
    ENDIF

    ! destroy everything
    CALL VecDestroy(matPETSC%rhs_vec, ierr); CHKERRA(ierr)
    CALL VecDestroy(matPETSC%solPETSC_vec, ierr); CHKERRA(ierr)
    CALL MatDestroy(matPETSC%matK, ierr); CHKERRA(ierr)
    CALL KSPDestroy(matPETSC%ksp, ierr); CHKERRA(ierr)
  END SUBROUTINE terminate_PETSC

END MODULE solve_petsc

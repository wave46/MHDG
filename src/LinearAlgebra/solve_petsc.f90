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
  PRIVATE :: setup_polynomial_multigrid, set_multigrid_subsolvers, set_multigrid_reuse, create_trace_transfer_matrix
  PRIVATE :: level_degree, level_edge, edge_prolongation, trace_projection, insert_trace_transfers
#ifdef TOR3D
  PRIVATE :: lateral_trace_product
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
     PetscInt                           :: its_at_build ! Outer iterations at the last multigrid rebuild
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
       matPETSC%its_at_build = 0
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


  LOGICAL FUNCTION use_trace_guess()
    use_trace_guess = .NOT. lssolver%igz .AND. lssolver%kspmethd /= 'KSPPREONLY' .AND. &
         numer%newton_formulation == 'absolute'
  END FUNCTION use_trace_guess

  SUBROUTINE set_trace_guess(system, guess)
    TYPE(PETSC_STRUC), INTENT(INOUT) :: system
    REAL*8, INTENT(IN) :: guess(:)
    PetscErrorCode :: ierr

    ! PETSc vector ownership can differ from mesh ownership, as for the RHS.
    CALL VecSetValues(system%solPETSC_vec, system%n, system%loc2glob-1, guess, INSERT_VALUES, ierr); CHKERRA(ierr)
    CALL VecAssemblyBegin(system%solPETSC_vec, ierr); CHKERRA(ierr)
    CALL VecAssemblyEnd(system%solPETSC_vec, ierr); CHKERRA(ierr)
  END SUBROUTINE set_trace_guess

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
    PetscBool             :: factor_available, reuse
    LOGICAL               :: multilevel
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
    CALL KSPSetInitialGuessNonzero(matPETSC%ksp, MERGE(PETSC_TRUE,PETSC_FALSE,use_trace_guess()), ierr); CHKERRA(ierr)

    ! set solver and preconditione type from param.txt
    CALL set_ksp_pc_type(ksp_type,pc_type)
    multilevel = lssolver%pctype == 'PCMG' .AND. lssolver%mglevels > 1
    ! A Krylov smoother makes the cycle nonlinear. Revival promotes GMRES to flexible GMRES.
    IF (multilevel .AND. lssolver%kspmethd == 'KSPGMRES') ksp_type = KSPFGMRES
    CALL KSPSetType(matPETSC%ksp,ksp_type, ierr); CHKERRA(ierr)
    IF (multilevel .AND. lssolver%kspmethd == 'KSPGMRES') THEN
       CALL KSPGMRESSetRestart(matPETSC%ksp, INT(lssolver%gmresres,KIND=KIND(matPETSC%n)), ierr); CHKERRA(ierr)
    ENDIF
    IF (use_trace_guess()) THEN
       ! An unchanged trace can pass Newton's update test. Keep the requested KSP tolerances.
#if PETSC_VERSION_GE(3,20,0)
       CALL KSPSetMinimumIterations(matPETSC%ksp, INT(1,KIND=KIND(matPETSC%n)), ierr); CHKERRA(ierr)
#else
       ! Older PETSc skips convergence checks through the specified iteration.
       CALL KSPSetCheckNormIteration(matPETSC%ksp, INT(0,KIND=KIND(matPETSC%n)), ierr); CHKERRA(ierr)
#endif
    ENDIF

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
    IF (lssolver%pctype == 'PCMG') CALL setup_polynomial_multigrid(matPETSC)

    SELECT CASE (lssolver%rprecond)
    CASE (1)
       reuse = PETSC_FALSE
    CASE (2)
       reuse = MOD(ir-1,lssolver%Nrprecond) /= 0
    CASE (3)
       reuse = matPETSC%its /= lssolver%kspitmax
    CASE (4)
       IF (.NOT. multilevel) ERROR STOP 'PETSc rprecond = 4 requires multilevel PCMG'
       ! Compare with the last fresh hierarchy, even after several consecutive reuses.
       reuse = ir > 1 .AND. matPETSC%its_at_build > 0 .AND. matPETSC%its < lssolver%kspitmax .AND. &
            matPETSC%its < 1.25d0*matPETSC%its_at_build
    CASE DEFAULT
       ERROR STOP 'Invalid PETSc rprecond'
    END SELECT
    IF (.NOT. reuse .AND. MPIvar%glob_id == 0 .AND. lssolver%rprecond /= 1 .AND. &
         (ir /= 1 .OR. lssolver%rprecond == 3)) WRITE(*,*) 'PETSC is re-computing preconditioner'

    ! Decide before Galerkin setup so the coarse matrix and its factors refresh together.
    IF (multilevel) CALL set_multigrid_reuse(matPETSC, reuse)
    CALL PCSetUp(matPETSC%pc, ierr); CHKERRA(ierr)
    CALL KSPSetUp(matPETSC%ksp, ierr); CHKERRA(ierr)
    IF (multilevel) THEN
       CALL set_multigrid_subsolvers(matPETSC%pc)
    ELSE
       CALL KSPSetReusePreconditioner(matPETSC%ksp, reuse, ierr); CHKERRA(ierr)
    ENDIF

    ! print out the residue
    IF(lssolver%kspitrace .EQ. 1) THEN
       CALL PetscViewerAndFormatCreate(PETSC_VIEWER_STDOUT_WORLD,PETSC_VIEWER_DEFAULT,vf,ierr)
       CALL KSPMonitorSet(matPETSC%ksp,KSPMonitorTrueResidual,vf,PetscViewerAndFormatDestroy,ierr)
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

    IF (multilevel .AND. .NOT. reuse) matPETSC%its_at_build = matPETSC%its

    ! compute the unpreconditioned relative residue
    CALL compute_residue

    IF (lssolver%timing) THEN
       CALL cpu_TIME(tpe)
       CALL system_CLOCK(cke, clock_rate)
       timing%rlstime4 = timing%rlstime4 + (cke - cks)/REAL(clock_rate)
       timing%clstime4 = timing%clstime4 + tpe - tps
    END IF
  END SUBROUTINE solve_mat_PETSC

  SUBROUTINE setup_polynomial_multigrid(system)
    TYPE(PETSC_STRUC), INTENT(IN) :: system
    KSP :: coarse, smoother
    PC :: coarse_pc, smoother_pc
    Mat :: prolongation, restriction
    PetscInt :: levels, level
    INTEGER :: depth
    PetscErrorCode :: ierr

    CALL PCMGGetLevels(system%pc, levels, ierr); CHKERRA(ierr)
    IF (levels > 0) RETURN
    levels = lssolver%mglevels
    CALL PCMGSetLevels(system%pc, levels, PETSC_NULL_MPI_COMM, ierr); CHKERRA(ierr)
    SELECT CASE (lssolver%mgtypeform)
    CASE (1)
       CALL PCMGSetType(system%pc, PC_MG_MULTIPLICATIVE, ierr); CHKERRA(ierr)
    CASE (2)
       CALL PCMGSetType(system%pc, PC_MG_ADDITIVE, ierr); CHKERRA(ierr)
    CASE (3)
       CALL PCMGSetType(system%pc, PC_MG_FULL, ierr); CHKERRA(ierr)
    CASE (4)
       CALL PCMGSetType(system%pc, PC_MG_KASKADE, ierr); CHKERRA(ierr)
    END SELECT
    IF (levels == 1) RETURN
    IF (lssolver%mgcycletype == 2) THEN
       CALL PCMGSetCycleType(system%pc, PC_MG_CYCLE_W, ierr); CHKERRA(ierr)
    ELSE
       CALL PCMGSetCycleType(system%pc, PC_MG_CYCLE_V, ierr); CHKERRA(ierr)
    ENDIF
    DO level = levels-1, 1, -1
       depth = levels-1-level
#ifdef TOR3D
       CALL create_trace_transfers_3d(system, prolongation, restriction, depth)
#else
       CALL create_trace_transfers_2d(system, prolongation, restriction, depth)
#endif
       CALL PCMGSetInterpolation(system%pc, level, prolongation, ierr); CHKERRA(ierr)
       CALL PCMGSetRestriction(system%pc, level, restriction, ierr); CHKERRA(ierr)
       CALL MatDestroy(prolongation, ierr); CHKERRA(ierr)
       CALL MatDestroy(restriction, ierr); CHKERRA(ierr)
    END DO
    CALL PCMGSetGalerkin(system%pc, PC_MG_GALERKIN_BOTH, ierr); CHKERRA(ierr)

    CALL PCMGGetCoarseSolve(system%pc, coarse, ierr); CHKERRA(ierr)
    CALL KSPSetType(coarse, KSPPREONLY, ierr); CHKERRA(ierr)
    CALL KSPGetPC(coarse, coarse_pc, ierr); CHKERRA(ierr)
    CALL PCSetType(coarse_pc, PCLU, ierr); CHKERRA(ierr)
#if defined(PARALL) && defined(PETSC_HAVE_MUMPS)
    CALL PCFactorSetMatSolverType(coarse_pc, MATSOLVERMUMPS, ierr); CHKERRA(ierr)
#endif

    DO level = 1, levels-1
       CALL PCMGGetSmoother(system%pc, level, smoother, ierr); CHKERRA(ierr)
       IF (level == levels-1) THEN
          CALL KSPSetOperators(smoother, system%matK, system%matK, ierr); CHKERRA(ierr)
       ENDIF
       CALL KSPSetType(smoother, KSPGMRES, ierr); CHKERRA(ierr)
       CALL KSPSetInitialGuessNonzero(smoother, PETSC_TRUE, ierr); CHKERRA(ierr)
       CALL KSPSetNormType(smoother, KSP_NORM_UNPRECONDITIONED, ierr); CHKERRA(ierr)
       CALL KSPSetTolerances(smoother, PETSC_DEFAULT_REAL, PETSC_DEFAULT_REAL, PETSC_DEFAULT_REAL, 5, ierr)
       CHKERRA(ierr)
       CALL KSPGetPC(smoother, smoother_pc, ierr); CHKERRA(ierr)
       CALL PCSetType(smoother_pc, PCASM, ierr); CHKERRA(ierr)
       CALL PCASMSetType(smoother_pc, PC_ASM_RESTRICT, ierr); CHKERRA(ierr)
       CALL PCASMSetOverlap(smoother_pc, INT(3,KIND=KIND(levels)), ierr); CHKERRA(ierr)
#if PETSC_VERSION_GE(3,26,0)
       CALL PCASMSetLocalSubdomains(smoother_pc, INT(1,KIND=KIND(levels)), PETSC_NULL_IS_ARRAY, PETSC_NULL_IS_ARRAY, ierr)
#else
       CALL PCASMSetLocalSubdomains(smoother_pc, INT(1,KIND=KIND(levels)), [PETSC_NULL_IS], [PETSC_NULL_IS], ierr)
#endif
       CHKERRA(ierr)
    END DO
  END SUBROUTINE setup_polynomial_multigrid

  SUBROUTINE set_multigrid_reuse(system, reuse)
    TYPE(PETSC_STRUC), INTENT(IN) :: system
    PetscBool, INTENT(IN) :: reuse
    KSP :: solver
    PetscInt :: level
    PetscErrorCode :: ierr

    CALL KSPSetReusePreconditioner(system%ksp, reuse, ierr); CHKERRA(ierr)
    CALL PCMGGetCoarseSolve(system%pc, solver, ierr); CHKERRA(ierr)
    CALL KSPSetReusePreconditioner(solver, reuse, ierr); CHKERRA(ierr)
    DO level = 1, lssolver%mglevels-1
       CALL PCMGGetSmoother(system%pc, level, solver, ierr); CHKERRA(ierr)
       CALL KSPSetReusePreconditioner(solver, reuse, ierr); CHKERRA(ierr)
    END DO
  END SUBROUTINE set_multigrid_reuse

  SUBROUTINE set_multigrid_subsolvers(multigrid)
    PC, INTENT(IN) :: multigrid
    KSP :: smoother
#if PETSC_VERSION_LT(3,23,0)
    KSP, ALLOCATABLE :: subdomain_solvers(:)
#else
    KSP, POINTER :: subdomain_solvers(:)
#endif
    PC :: schwarz, subdomain_pc
    PetscInt :: local_count, level, levels
#if PETSC_VERSION_GE(3,23,0)
    PetscInt :: first_local
#endif
    PetscErrorCode :: ierr
    INTEGER :: block

    ! PETSc creates the Schwarz subdomain solvers during setup.
    CALL PCMGGetLevels(multigrid, levels, ierr); CHKERRA(ierr)
    DO level = 1, levels-1
       CALL PCMGGetSmoother(multigrid, level, smoother, ierr); CHKERRA(ierr)
       CALL KSPGetPC(smoother, schwarz, ierr); CHKERRA(ierr)
#if PETSC_VERSION_LT(3,23,0)
       ! The older Fortran interface copies handles into an array provided by the caller.
       CALL PCASMGetSubKSP(schwarz, local_count, PETSC_NULL_INTEGER, PETSC_NULL_KSP, ierr); CHKERRA(ierr)
       ALLOCATE(subdomain_solvers(local_count))
       IF (local_count > 0) THEN
          CALL PCASMGetSubKSP(schwarz, local_count, PETSC_NULL_INTEGER, subdomain_solvers, ierr); CHKERRA(ierr)
       ENDIF
#else
       NULLIFY(subdomain_solvers)
       CALL PCASMGetSubKSP(schwarz, local_count, first_local, subdomain_solvers, ierr); CHKERRA(ierr)
#endif
       DO block = 1, local_count
          CALL KSPSetType(subdomain_solvers(block), KSPPREONLY, ierr); CHKERRA(ierr)
          CALL KSPGetPC(subdomain_solvers(block), subdomain_pc, ierr); CHKERRA(ierr)
          IF (level == levels-1) THEN
             CALL PCSetType(subdomain_pc, PCLU, ierr); CHKERRA(ierr)
#if defined(PETSC_HAVE_MUMPS)
             CALL PCFactorSetMatSolverType(subdomain_pc, MATSOLVERMUMPS, ierr); CHKERRA(ierr)
#endif
          ELSE
             CALL PCSetType(subdomain_pc, PCILU, ierr); CHKERRA(ierr)
             CALL PCFactorSetLevels(subdomain_pc, INT(1,KIND=KIND(levels)), ierr); CHKERRA(ierr)
          ENDIF
       END DO
#if PETSC_VERSION_LT(3,23,0)
       DEALLOCATE(subdomain_solvers)
#elif PETSC_VERSION_GE(3,24,0)
       CALL PCASMRestoreSubKSP(schwarz, local_count, first_local, subdomain_solvers, ierr); CHKERRA(ierr)
#elif PETSC_VERSION_GE(3,23,0)
       ! PETSc 3.23 returns a borrowed pointer without a restore binding.
       NULLIFY(subdomain_solvers)
#endif
    END DO
  END SUBROUTINE set_multigrid_subsolvers

  ! Revival counts coarsening steps from the original degree, independently on each axis.
  INTEGER FUNCTION level_degree(degree, depth)
    INTEGER, INTENT(IN) :: degree, depth
    level_degree = degree
    IF (depth > 0) level_degree = MAX(1,degree/(2*depth))
  END FUNCTION level_degree

  SUBROUTINE level_edge(geometry, degree, coarse_degree, interpolation, fine_basis, coarse_basis)
    USE reference_element, ONLY: feketeNodes1D
    TYPE(Reference_element_type), INTENT(IN) :: geometry
    INTEGER, INTENT(IN) :: degree, coarse_degree
    REAL*8, INTENT(OUT) :: interpolation(:,:), fine_basis(:,:), coarse_basis(:,:)
    TYPE(Reference_element_type) :: edge
    REAL*8 :: to_geometry(degree+1,geometry%Nfacenodes)

    ! All levels integrate on the original curved mesh and quadrature.
    IF (degree == geometry%Ndeg) THEN
       fine_basis = geometry%N1D
       CALL edge_prolongation(geometry, coarse_degree, interpolation, coarse_basis)
    ELSE
       CALL edge_prolongation(geometry, degree, to_geometry, fine_basis)
       edge%Ndeg = degree
       edge%Nfacenodes = degree+1
       CALL feketeNodes1D(edge)
       ALLOCATE(edge%N1D, source=fine_basis)
       CALL edge_prolongation(edge, coarse_degree, interpolation, coarse_basis)
       DEALLOCATE(edge%coord1d, edge%N1D)
    ENDIF
  END SUBROUTINE level_edge

#ifndef TOR3D
  SUBROUTINE create_trace_transfers_2d(system, prolongation, restriction, depth)
    TYPE(PETSC_STRUC), INTENT(IN) :: system
    Mat, INTENT(OUT) :: prolongation, restriction
    INTEGER, INTENT(IN) :: depth
    INTEGER :: face, element_face(2), fine_nodes, coarse_nodes, coarse_degree, gauss_nodes, equations
    INTEGER :: owned_faces, owned_face
    PetscInt :: fine_size, coarse_size, fine_offset, coarse_offset
    REAL*8, ALLOCATABLE :: interpolation(:,:), coarse_basis(:,:), fine_basis(:,:)
    REAL*8, ALLOCATABLE :: coordinates(:,:), tangent(:,:), weights(:), projection(:,:)
    MatType :: matrix_type
    PetscErrorCode :: ierr

    IF (refElPol%Ndeg < 2) ERROR STOP 'PETSc polynomial multigrid requires a fine order of at least two'
    fine_nodes = level_degree(refElPol%Ndeg,depth)+1
    coarse_degree = level_degree(refElPol%Ndeg,depth+1)
    IF (fine_nodes == coarse_degree+1) ERROR STOP 'Too many multigrid levels for the trace degree'
    coarse_nodes = coarse_degree + 1
    equations = phys%Neq
    gauss_nodes = refElPol%NGauss1D
    owned_faces = Mesh%ukf
#ifdef PARALL
    owned_faces = owned_faces - COUNT(Mesh%ghostfaces(1:Mesh%ukf) == 1)
#endif
    fine_size = INT(owned_faces, KIND=KIND(fine_size)) * fine_nodes * equations
    coarse_size = INT(owned_faces, KIND=KIND(coarse_size)) * coarse_nodes * equations
    IF (depth == 0 .AND. fine_size /= system%n) ERROR STOP 'PETSc multigrid trace size does not match the assembled system'

    ALLOCATE(interpolation(coarse_nodes,fine_nodes), coarse_basis(gauss_nodes,coarse_nodes))
    ALLOCATE(fine_basis(gauss_nodes,fine_nodes))
    CALL level_edge(refElPol, fine_nodes-1, coarse_degree, interpolation, fine_basis, coarse_basis)

    CALL MatGetType(system%matK, matrix_type, ierr); CHKERRA(ierr)
    CALL create_trace_transfer_matrix(prolongation, matrix_type, fine_size, coarse_size, INT(coarse_nodes,KIND=KIND(coarse_size)))
    CALL create_trace_transfer_matrix(restriction, matrix_type, coarse_size, fine_size, INT(fine_nodes,KIND=KIND(fine_size)))
    ALLOCATE(coordinates(refElPol%Nfacenodes,2), tangent(gauss_nodes,2), weights(gauss_nodes))
    ALLOCATE(projection(coarse_nodes,fine_nodes))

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
       ! L2 restriction weights the face integral by its geometry, including the cylindrical radius.
       CALL trace_projection(fine_basis, coarse_basis, weights, projection)

       ! The local CSR rows pack owned faces in mesh order. The global trace ID
       ! determines where the block is inserted even if PETSc owns it on another rank.
       fine_offset = (system%loc2glob(owned_face*refElPol%Nfacenodes*equations+1)-1)/refElPol%Nfacenodes
       coarse_offset = fine_offset * coarse_nodes
       fine_offset = fine_offset * fine_nodes
       owned_face = owned_face + 1
       CALL insert_trace_transfers(prolongation, restriction, fine_offset, coarse_offset, interpolation, projection)
    END DO

    CALL MatAssemblyBegin(prolongation, MAT_FINAL_ASSEMBLY, ierr); CHKERRA(ierr)
    CALL MatAssemblyEnd(prolongation, MAT_FINAL_ASSEMBLY, ierr); CHKERRA(ierr)
    CALL MatAssemblyBegin(restriction, MAT_FINAL_ASSEMBLY, ierr); CHKERRA(ierr)
    CALL MatAssemblyEnd(restriction, MAT_FINAL_ASSEMBLY, ierr); CHKERRA(ierr)
    IF (MPIvar%glob_id == 0) &
         PRINT '(A,I0,A,I0)', ' PETSc multigrid trace orders: ', coarse_degree, ' -> ', fine_nodes-1
  END SUBROUTINE create_trace_transfers_2d
#else
  SUBROUTINE create_trace_transfers_3d(system, prolongation, restriction, depth)
    USE reference_element, ONLY: create_reference_element, compute_shape_functions_at_interp_points
    TYPE(PETSC_STRUC), INTENT(IN) :: system
    Mat, INTENT(OUT) :: prolongation, restriction
    INTEGER, INTENT(IN) :: depth
    TYPE(Reference_element_type) :: coarse_pol, fine_pol
    REAL*8, ALLOCATABLE :: to_geometry(:,:), fine_end_basis(:,:), fine_edge_basis(:,:), fine_tor_basis(:,:)
    INTEGER :: pol_degree, tor_degree, coarse_end_nodes, fine_end_nodes, coarse_side_nodes, fine_side_nodes
    INTEGER :: pol_nodes, coarse_pol_nodes, tor_nodes, coarse_tor_nodes, gauss_end, gauss_edge
    INTEGER :: owned_elements, owned_faces, global_elements, global_faces
    INTEGER :: element, face, element_face(2), sector, local_face
    PetscInt :: fine_end_block, fine_side_block, coarse_end_block, coarse_side_block
    PetscInt :: local_sector, global_coarse_sector, local_fine, local_coarse, global_coarse, global_fine
    PetscInt :: fine_offset, coarse_offset, global_entity, local_offset
    REAL*8, ALLOCATABLE :: end_interpolation(:,:), end_basis(:,:), end_projection(:,:)
    REAL*8, ALLOCATABLE :: edge_interpolation(:,:), edge_basis(:,:), edge_projection(:,:)
    REAL*8, ALLOCATABLE :: tor_interpolation(:,:), tor_basis(:,:), tor_projection(:,:)
    REAL*8, ALLOCATABLE :: side_interpolation(:,:), side_projection(:,:)
    REAL*8, ALLOCATABLE :: end_coordinates(:,:), edge_coordinates(:,:), dxi(:,:), deta(:,:), tangent(:,:)
    REAL*8, ALLOCATABLE :: end_weights(:), edge_weights(:)
    MatType :: matrix_type
    PetscErrorCode :: ierr

    IF (Mesh%elemType /= 0) ERROR STOP '3D PETSc polynomial multigrid currently requires triangular poloidal elements'
    pol_degree = level_degree(refElPol%Ndeg,depth+1)
    tor_degree = level_degree(refElTor%Ndeg,depth+1)
    pol_nodes = level_degree(refElPol%Ndeg,depth)+1
    tor_nodes = level_degree(refElTor%Ndeg,depth)+1
    IF (pol_nodes == pol_degree+1 .AND. tor_nodes == tor_degree+1) &
         ERROR STOP 'Too many multigrid levels for the trace degrees'
    CALL create_reference_element(coarse_pol, 2, pol_degree, verbose=0)
    fine_end_nodes = pol_nodes*(pol_nodes+1)/2
    coarse_end_nodes = coarse_pol%Nnodes2D
    coarse_pol_nodes = coarse_pol%Nfacenodes
    coarse_tor_nodes = tor_degree + 1
    fine_side_nodes = pol_nodes * tor_nodes
    coarse_side_nodes = coarse_pol_nodes * coarse_tor_nodes
    gauss_end = refElPol%NGauss2D
    gauss_edge = refElPol%NGauss1D

    owned_elements = Mesh%Nelems
    owned_faces = Mesh%ukf
    global_elements = Mesh%Nelems
    global_faces = Mesh%ukf
#ifdef PARALL
    owned_elements = owned_elements - COUNT(Mesh%ghostelems == 1)
    owned_faces = owned_faces - COUNT(Mesh%ghostfaces(1:Mesh%ukf) == 1)
    global_elements = Mesh%Nel_glob
    global_faces = Mesh%Nfa_glob - Mesh%Ndir_glob
#endif
    fine_end_block = fine_end_nodes * phys%Neq
    fine_side_block = fine_side_nodes * phys%Neq
    coarse_end_block = coarse_end_nodes * phys%Neq
    coarse_side_block = coarse_side_nodes * phys%Neq
    local_sector = owned_elements * fine_end_block + owned_faces * fine_side_block
    global_coarse_sector = global_elements * coarse_end_block + global_faces * coarse_side_block
    local_fine = numer%ntor * local_sector
    local_coarse = numer%ntor * (owned_elements * coarse_end_block + owned_faces * coarse_side_block)
    global_fine = numer%ntor * (global_elements * fine_end_block + global_faces * fine_side_block)
    global_coarse = numer%ntor * global_coarse_sector
    IF (depth == 0 .AND. local_fine /= system%n) ERROR STOP '3D PETSc multigrid trace size does not match the assembled system'

    CALL MatGetType(system%matK, matrix_type, ierr); CHKERRA(ierr)
    ! Sector-major numbering can split a face block across PETSc ownership ranges.
    CALL create_trace_transfer_matrix(prolongation, matrix_type, local_fine, local_coarse, &
         INT(MAX(coarse_end_nodes,coarse_side_nodes),KIND=KIND(local_coarse)), global_coarse-local_coarse)
    CALL create_trace_transfer_matrix(restriction, matrix_type, local_coarse, local_fine, &
         INT(MAX(fine_end_nodes,fine_side_nodes),KIND=KIND(local_fine)), global_fine-local_fine)

    ALLOCATE(end_interpolation(fine_end_nodes,coarse_end_nodes), end_basis(gauss_end,coarse_end_nodes))
    ALLOCATE(end_projection(coarse_end_nodes,fine_end_nodes))
    IF (depth == 0) THEN
       CALL compute_shape_functions_at_interp_points(coarse_pol, refElPol, end_interpolation)
       fine_end_basis = refElPol%N2D
    ELSE
       CALL create_reference_element(fine_pol, 2, pol_nodes-1, verbose=0)
       ALLOCATE(to_geometry(refElPol%Nnodes2D,fine_end_nodes))
       CALL compute_shape_functions_at_interp_points(fine_pol, refElPol, to_geometry)
       fine_end_basis = MATMUL(refElPol%N2D, to_geometry)
       CALL compute_shape_functions_at_interp_points(coarse_pol, fine_pol, end_interpolation)
       CALL free_reference_element_pol(fine_pol)
    ENDIF
    end_basis = MATMUL(fine_end_basis, end_interpolation)
    CALL free_reference_element_pol(coarse_pol)

    ALLOCATE(edge_interpolation(coarse_pol_nodes,pol_nodes), edge_basis(gauss_edge,coarse_pol_nodes))
    ALLOCATE(edge_projection(coarse_pol_nodes,pol_nodes))
    ALLOCATE(fine_edge_basis(gauss_edge,pol_nodes))
    CALL level_edge(refElPol, pol_nodes-1, pol_degree, edge_interpolation, fine_edge_basis, edge_basis)
    ALLOCATE(tor_interpolation(coarse_tor_nodes,tor_nodes), tor_basis(refElTor%NGauss1D,coarse_tor_nodes))
    ALLOCATE(tor_projection(coarse_tor_nodes,tor_nodes))
    ALLOCATE(fine_tor_basis(refElTor%NGauss1D,tor_nodes))
    CALL level_edge(refElTor, tor_nodes-1, tor_degree, tor_interpolation, fine_tor_basis, tor_basis)
    CALL trace_projection(fine_tor_basis, tor_basis, refElTor%gauss_weights1D, tor_projection)
    ALLOCATE(side_interpolation(coarse_side_nodes,fine_side_nodes), side_projection(coarse_side_nodes,fine_side_nodes))
    side_interpolation = lateral_trace_product(edge_interpolation, tor_interpolation)

    ALLOCATE(end_coordinates(refElPol%Nnodes2D,2), dxi(gauss_end,2), deta(gauss_end,2), end_weights(gauss_end))
    ALLOCATE(edge_coordinates(refElPol%Nfacenodes,2), tangent(gauss_edge,2), edge_weights(gauss_edge))
    local_face = 0
    DO element = 1, Mesh%Nelems
#ifdef PARALL
       IF (Mesh%ghostelems(element) == 1) CYCLE
       global_entity = Mesh%loc2glob_el(element) - 1
#else
       global_entity = element - 1
#endif
       end_coordinates = Mesh%X(Mesh%T(element,:),:)
       dxi = MATMUL(refElPol%Nxi2D, end_coordinates)
       deta = MATMUL(refElPol%Neta2D, end_coordinates)
       end_weights = refElPol%gauss_weights2D * ABS(dxi(:,1)*deta(:,2) - dxi(:,2)*deta(:,1))
       ! Retain revival's cylindrical weight in the projection on both face types.
       IF (switch%axisym) end_weights = end_weights * MATMUL(refElPol%N2D, end_coordinates(:,1))
       CALL trace_projection(fine_end_basis, end_basis, end_weights, end_projection)

       local_offset = local_face * fine_end_block
       local_face = local_face + 1
       DO sector = 0, numer%ntor-1
          IF (depth == 0) THEN
             fine_offset = system%loc2glob(sector*local_sector + local_offset + 1) - 1
          ELSE
             fine_offset = sector*(global_fine/numer%ntor) + global_entity*fine_end_block
          ENDIF
          coarse_offset = sector*global_coarse_sector + global_entity*coarse_end_block
          CALL insert_trace_transfers(prolongation, restriction, fine_offset, coarse_offset, &
               TRANSPOSE(end_interpolation), end_projection)
       END DO
    END DO

    local_face = 0
    DO face = 1, Mesh%ukf
#ifdef PARALL
       IF (Mesh%ghostfaces(face) == 1) CYCLE
       global_entity = Mesh%loc2glob_fa(face) - 1
#else
       global_entity = face - 1
#endif
       IF (face <= Mesh%Nintfaces) THEN
          element_face = Mesh%intfaces(face,1:2)
       ELSE
          element_face = Mesh%extfaces(face-Mesh%Nintfaces,1:2)
       ENDIF
       edge_coordinates = Mesh%X(Mesh%T(element_face(1),refElPol%Face_nodes(element_face(2),:)),:)
       tangent = MATMUL(refElPol%Nxi1D, edge_coordinates)
       edge_weights = refElPol%gauss_weights1D * NORM2(tangent, DIM=2)
       IF (switch%axisym) edge_weights = edge_weights * MATMUL(refElPol%N1D, edge_coordinates(:,1))
       CALL trace_projection(fine_edge_basis, edge_basis, edge_weights, edge_projection)
       ! The lateral measure separates into edge and toroidal factors. The
       ! constant angular width cancels from each sector's projection.
       side_projection = lateral_trace_product(edge_projection, tor_projection)

       local_offset = owned_elements*fine_end_block + local_face*fine_side_block
       local_face = local_face + 1
       DO sector = 0, numer%ntor-1
          IF (depth == 0) THEN
             fine_offset = system%loc2glob(sector*local_sector + local_offset + 1) - 1
          ELSE
             fine_offset = sector*(global_fine/numer%ntor) + global_elements*fine_end_block + global_entity*fine_side_block
          ENDIF
          coarse_offset = sector*global_coarse_sector + global_elements*coarse_end_block + global_entity*coarse_side_block
          CALL insert_trace_transfers(prolongation, restriction, fine_offset, coarse_offset, side_interpolation, side_projection)
       END DO
    END DO

    CALL MatAssemblyBegin(prolongation, MAT_FINAL_ASSEMBLY, ierr); CHKERRA(ierr)
    CALL MatAssemblyEnd(prolongation, MAT_FINAL_ASSEMBLY, ierr); CHKERRA(ierr)
    CALL MatAssemblyBegin(restriction, MAT_FINAL_ASSEMBLY, ierr); CHKERRA(ierr)
    CALL MatAssemblyEnd(restriction, MAT_FINAL_ASSEMBLY, ierr); CHKERRA(ierr)
    IF (MPIvar%glob_id == 0) PRINT '(2(A,I0,A,I0))', ' PETSc multigrid poloidal orders: ', pol_degree, ' -> ', pol_nodes-1, &
         ', toroidal orders: ', tor_degree, ' -> ', tor_nodes-1
  END SUBROUTINE create_trace_transfers_3d

  FUNCTION lateral_trace_product(poloidal, toroidal) RESULT(product)
    REAL*8, INTENT(IN) :: poloidal(:,:), toroidal(:,:)
    REAL*8 :: product(SIZE(poloidal,1)*SIZE(toroidal,1), SIZE(poloidal,2)*SIZE(toroidal,2))
    INTEGER :: row, column, rows, columns

    rows = SIZE(poloidal,1)
    columns = SIZE(poloidal,2)
    ! Poloidal nodes vary fastest in the HDG lateral trace.
    DO column = 1, SIZE(toroidal,2)
       DO row = 1, SIZE(toroidal,1)
          product((row-1)*rows+1:row*rows,(column-1)*columns+1:column*columns) = toroidal(row,column)*poloidal
       END DO
    END DO
  END FUNCTION lateral_trace_product
#endif

  SUBROUTINE create_trace_transfer_matrix(matrix, matrix_type, local_rows, local_columns, entries_per_row, remote_columns)
    Mat, INTENT(OUT) :: matrix
    MatType, INTENT(IN) :: matrix_type
    PetscInt, INTENT(IN) :: local_rows, local_columns, entries_per_row
    PetscInt, OPTIONAL, INTENT(IN) :: remote_columns
    PetscInt :: diagonal_entries, off_diagonal_entries
    PetscErrorCode :: ierr

    off_diagonal_entries = 0
    IF (PRESENT(remote_columns)) off_diagonal_entries = MIN(entries_per_row, remote_columns)
    diagonal_entries = MIN(entries_per_row, local_columns)
    CALL MatCreate(PETSC_COMM_WORLD, matrix, ierr); CHKERRA(ierr)
    CALL MatSetSizes(matrix, local_rows, local_columns, PETSC_DETERMINE, PETSC_DETERMINE, ierr); CHKERRA(ierr)
    CALL MatSetType(matrix, matrix_type, ierr); CHKERRA(ierr)
    CALL MatSeqAIJSetPreallocation(matrix, diagonal_entries, PETSC_NULL_INTEGER_ARRAY, ierr); CHKERRA(ierr)
    CALL MatMPIAIJSetPreallocation(matrix, diagonal_entries, PETSC_NULL_INTEGER_ARRAY, &
         off_diagonal_entries, PETSC_NULL_INTEGER_ARRAY, ierr); CHKERRA(ierr)
  END SUBROUTINE create_trace_transfer_matrix

  SUBROUTINE edge_prolongation(fine_edge, coarse_degree, interpolation, coarse_basis)
    USE reference_element, ONLY: feketeNodes1D, vandermonde_1d, orthopoly1D
    USE LinearAlgebra, ONLY: solve_linear_system
    TYPE(Reference_element_type), INTENT(IN) :: fine_edge
    INTEGER, INTENT(IN) :: coarse_degree
    REAL*8, INTENT(OUT) :: interpolation(:,:), coarse_basis(:,:)
    TYPE(Reference_element_type) :: coarse_edge
    REAL*8 :: vandermonde(coarse_degree+1,coarse_degree+1), polynomial(coarse_degree+1,fine_edge%Nfacenodes)
    INTEGER :: node

    coarse_edge%Ndeg = coarse_degree
    coarse_edge%Nfacenodes = coarse_degree + 1
    CALL feketeNodes1D(coarse_edge)
    CALL vandermonde_1d(vandermonde, coarse_edge)
    DO node = 1, fine_edge%Nfacenodes
       CALL orthopoly1D(fine_edge%coord1d(node), coarse_degree, polynomial(:,node))
    END DO
    ! A coarse polynomial is exactly representable at the fine nodes.
    CALL solve_linear_system(TRANSPOSE(vandermonde), polynomial, interpolation)
    coarse_basis = MATMUL(fine_edge%N1D, TRANSPOSE(interpolation))
    DEALLOCATE(coarse_edge%coord1d)
  END SUBROUTINE edge_prolongation

  SUBROUTINE trace_projection(fine_basis, coarse_basis, weights, projection)
    USE LinearAlgebra, ONLY: solve_linear_system
    REAL*8, INTENT(IN) :: fine_basis(:,:), coarse_basis(:,:), weights(:)
    REAL*8, INTENT(OUT) :: projection(:,:)
    REAL*8 :: weighted_basis(SIZE(coarse_basis,2),SIZE(coarse_basis,1))

    weighted_basis = TRANSPOSE(coarse_basis * SPREAD(weights, 2, SIZE(coarse_basis,2)))
    CALL solve_linear_system(MATMUL(weighted_basis, coarse_basis), MATMUL(weighted_basis, fine_basis), projection)
  END SUBROUTINE trace_projection

  SUBROUTINE insert_trace_transfers(prolongation, restriction, fine_offset, coarse_offset, interpolation, projection)
    Mat, INTENT(IN) :: prolongation, restriction
    PetscInt, INTENT(IN) :: fine_offset, coarse_offset
    REAL*8, INTENT(IN) :: interpolation(:,:), projection(:,:)
    PetscInt :: fine_rows(SIZE(interpolation,2)), coarse_rows(SIZE(interpolation,1))
    PetscInt :: fine_nodes, coarse_nodes
    INTEGER :: equation, node
    PetscErrorCode :: ierr

    fine_nodes = SIZE(fine_rows)
    coarse_nodes = SIZE(coarse_rows)
    DO equation = 1, phys%Neq
       fine_rows = fine_offset + [(node*phys%Neq+equation-1, node=0,fine_nodes-1)]
       coarse_rows = coarse_offset + [(node*phys%Neq+equation-1, node=0,coarse_nodes-1)]
       CALL MatSetValues(prolongation, fine_nodes, fine_rows, coarse_nodes, coarse_rows, interpolation, INSERT_VALUES, ierr)
       CHKERRA(ierr)
       CALL MatSetValues(restriction, coarse_nodes, coarse_rows, fine_nodes, fine_rows, TRANSPOSE(projection), INSERT_VALUES, ierr)
       CHKERRA(ierr)
    END DO
  END SUBROUTINE insert_trace_transfers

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

MODULE solver_status
  USE MPI_OMP, ONLY: MPIvar
  USE mpi, ONLY: MPI_ALLREDUCE, MPI_BCAST, MPI_ABORT, MPI_COMM_WORLD, MPI_INTEGER, MPI_CHARACTER, MPI_MAX, MPI_MIN
  USE, INTRINSIC :: ieee_arithmetic, ONLY: ieee_is_finite
  IMPLICIT NONE
  PRIVATE
  PUBLIC :: solver_status_t, solve_success, solve_retry, solve_fatal
  PUBLIC :: agree_solver_status, stop_on_solver_failure, finite_solver_values, petsc_convergence_status

  PUBLIC :: petsc_pc_failure_status

  INTEGER, PARAMETER :: solve_success = 0, solve_retry = 1, solve_fatal = 2

  TYPE :: solver_status_t
     INTEGER :: outcome = solve_success
     INTEGER :: backend_code = 0
     CHARACTER(LEN=160) :: message = ''
  END TYPE solver_status_t

CONTAINS

  LOGICAL FUNCTION finite_solver_values(values)
    REAL*8, INTENT(IN) :: values(:)

    finite_solver_values = ALL(ieee_is_finite(values))
  END FUNCTION finite_solver_values

  FUNCTION petsc_convergence_status(reason) RESULT(status)
    INTEGER, INTENT(IN) :: reason
    TYPE(solver_status_t) :: status

    IF (reason > 0) RETURN
    status%backend_code = reason
    status%message = 'PETSc KSP did not converge'
    ! Stable KSPConvergedReason values: NULL, ITS, DTOL, BREAKDOWN, BREAKDOWN_BICG, NANORINF.
    SELECT CASE (reason)
    CASE (-2,-3,-4,-5,-6,-9)
       status%outcome = solve_retry
    CASE DEFAULT
       ! Includes incompatible methods/preconditioners and unclassified PC failures.
       status%outcome = solve_fatal
    END SELECT
  END FUNCTION petsc_convergence_status

  FUNCTION petsc_pc_failure_status(pc_reason, previous_success, mumps_info) RESULT(status)
    INTEGER, INTENT(IN) :: pc_reason
    LOGICAL, INTENT(IN) :: previous_success
    INTEGER, OPTIONAL, INTENT(IN) :: mumps_info(2)
    TYPE(solver_status_t) :: status
    CHARACTER(80) :: cause

    status = solver_status_t(solve_fatal, -11, '')
    ! PETSc PCFailedReason codes, also available in solver builds without PETSc.
    SELECT CASE (pc_reason)
    CASE (2) ! PC_FACTOR_NUMERIC_ZEROPIVOT
       cause = 'numerical zero pivot'
       status%outcome = solve_retry
    CASE (0,4) ! PC_NOERROR or PC_FACTOR_OTHER
       cause = 'unspecified preconditioner failure'
       IF (previous_success) status%outcome = solve_retry
    CASE (1)
       cause = 'structural zero pivot'
    CASE (3)
       cause = 'factorization out of memory'
    CASE DEFAULT
       cause = 'preconditioner setup or application error'
    END SELECT
    WRITE(status%message,'(3A,I0,A)') 'PETSc ',TRIM(cause),' (PC reason ',pc_reason,')'
    IF (PRESENT(mumps_info)) THEN
       ! INFOG(1) distinguishes a numerical singularity from a backend error
       ! even when PETSc can only report a generic factorization failure.
       IF (mumps_info(1) < 0) THEN
          status%outcome = solve_fatal
          IF (mumps_info(1) == -10 .AND. ANY(pc_reason == [0,2,4])) status%outcome = solve_retry
       ENDIF
       WRITE(status%message(LEN_TRIM(status%message)+1:),'(A,I0,A,I0)') &
            ', MUMPS INFOG(1:2) = ',mumps_info(1),', ',mumps_info(2)
    ENDIF
  END FUNCTION petsc_pc_failure_status

  SUBROUTINE agree_solver_status(status)
    TYPE(solver_status_t), INTENT(INOUT) :: status
    INTEGER :: outcome, owner, local_owner, ierr

    CALL MPI_ALLREDUCE(status%outcome, outcome, 1, MPI_INTEGER, MPI_MAX, MPI_COMM_WORLD, ierr)
    IF (outcome == solve_success) RETURN
    local_owner = HUGE(1)
    IF (status%outcome == outcome) local_owner = MPIvar%glob_id
    CALL MPI_ALLREDUCE(local_owner, owner, 1, MPI_INTEGER, MPI_MIN, MPI_COMM_WORLD, ierr)
    status%outcome = outcome
    CALL MPI_BCAST(status%backend_code, 1, MPI_INTEGER, owner, MPI_COMM_WORLD, ierr)
    CALL MPI_BCAST(status%message, LEN(status%message), MPI_CHARACTER, owner, MPI_COMM_WORLD, ierr)
  END SUBROUTINE agree_solver_status

  SUBROUTINE stop_on_solver_failure(status, context)
    TYPE(solver_status_t), INTENT(IN) :: status
    CHARACTER(LEN=*), OPTIONAL, INTENT(IN) :: context
    CHARACTER(LEN=32) :: label
    INTEGER :: ierr

    IF (status%outcome == solve_success) RETURN
    label = 'Linear solve'
    IF (PRESENT(context)) label = context
    IF (MPIvar%glob_id == 0) THEN
       WRITE(*,*) TRIM(label), ' failed: ', TRIM(status%message)
       WRITE(*,*) 'Failure outcome, backend code: ', status%outcome, status%backend_code
       FLUSH(6)
    ENDIF
    CALL MPI_ABORT(MPI_COMM_WORLD, 1, ierr)
    ERROR STOP 'Solver failed'
  END SUBROUTINE stop_on_solver_failure

END MODULE solver_status

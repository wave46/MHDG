!*****************************************
! project: MHDG
! file: solve_global_system.f90
! date: 23/07/2019
! Solve the global system
!*****************************************
MODULE global_system_solver
  IMPLICIT NONE
  PRIVATE
  PUBLIC :: solve_global_system

CONTAINS

#ifdef WITH_PETSC
   SUBROUTINE solve_global_system(status, ir)
#else
   SUBROUTINE solve_global_system(status)
#endif
  USE solver_status
  USE globals
  USE LinearAlgebra
#ifdef WITH_PASTIX
  USE solve_pastix, only: PASTIX_ERR_UNKNOWN, matPASTIX, init_mat_PASTIX, build_mat_PASTIX, check_mat_PASTIX, anal_mat_PASTIX, LU_mat_pastix, solve_mat_PASTIX, terminate_mat_PASTIX
#endif
#ifdef WITH_PSBLAS
  USE solve_psblas
#endif
#ifdef WITH_PETSC
  USE solve_petsc
#endif
  USE MPI_OMP
#ifdef PARALL
  USE Communications
#endif

  IMPLICIT NONE

#ifdef WITH_PETSC
  INTEGER, INTENT(IN) :: ir
#endif
  TYPE(solver_status_t), INTENT(OUT) :: status
  ! Return the full linear trial; Newton callers relax U, Q and trace together.
  ! Permit an unspecified numerical-stage failure to retry only after this backend has worked.
  INTEGER, SAVE :: last_successful_backend = 0
  INTEGER :: backend_error
  REAL, ALLOCATABLE   :: rhspert(:)
  REAL                :: pertamp
  REAL*8              :: errsol
  INTEGER*4           :: seed(34)
  REAL, ALLOCATABLE   :: u_tilde_exact(:)
  REAL, POINTER       :: u_tilde_check(:)
  INTEGER             :: i
  LOGICAL             :: check_error_amplification
#if defined(PARALL) || defined(WITH_PETSC)
  REAL*8, ALLOCATABLE :: aux_sol(:)
#endif
#ifdef PARALL
  INTEGER*4           :: j, ierr, Neq, Nfp
  INTEGER*4           :: ct, indg(refElPol%Nfacenodes*phys%Neq), indl(refElPol%Nfacenodes*phys%Neq)
#ifdef TOR3D
  INTEGER*4           :: Nfl, N2d, Np2d, itor, Nfaces, Nfdir, Nghostf, Nghoste, dd, ddl, ntorass
  INTEGER*4           :: indgp(refElPol%Nnodes2D*phys%Neq),indlp(refElPol%Nnodes2D*phys%Neq),indgt(refElTor%Nfl*phys%Neq),indlt(refElTor%Nfl*phys%Neq)
#endif
#endif
#ifdef PARALL
#ifdef WITH_PETSC
  INTEGER             :: total_n
  REAL*8, ALLOCATABLE :: aux_sol_glob_petsc(:)
  INTEGER             :: counts_recv(MPIvar%glob_size), displs(MPIvar%glob_size)
#endif
#endif
  !   integer             :: cks, clock_rate, cke, clock_start, clock_end
  !   real*8              :: time_start, time_finish, tps, tpe

  IF (utils%timing) THEN
     CALL cpu_TIME(timing%tps1)
     CALL system_CLOCK(timing%cks1, timing%clock_rate1)
  END IF

  !********************************
  ! Save rhs for accuracy check
  !********************************
  NULLIFY(u_tilde_check)
  status = solver_status_t()
  IF (.NOT. finite_solver_values(matK%vals) .OR. .NOT. finite_solver_values(rhs%vals)) &
       status = solver_status_t(solve_retry, 0, 'Nonfinite assembled matrix or RHS')
  CALL agree_solver_status(status)
  IF (status%outcome /= solve_success) THEN
     CALL discard_failed_solve()
     RETURN
  ENDIF
  check_error_amplification = switch%ckeramp .AND. lssolver%sollib .EQ. 1
  IF (check_error_amplification) THEN
     errsol = 0.
     pertamp = 1.e-6
     seed = 10
     ALLOCATE (rhspert(matK%n))
     ALLOCATE (u_tilde_check(SIZE(sol%u_tilde)))

     CALL RANDOM_SEED(put=seed)
     CALL RANDOM_NUMBER(rhspert)               ! rhspert is between 0-1
     rhspert = (1.+pertamp*2.*(0.5 - rhspert)) ! now it is between 1-eps and 1+eps
     rhspert = rhspert*rhs%vals

     u_tilde_check = sol%u_tilde
  END IF

  !********************************
  ! Compute the face solution
  !********************************
  IF (lssolver%sollib .EQ. 1) THEN
#ifdef WITH_PASTIX
     ! Solver dependent part-->PASTIX
     IF (matK%start) THEN
        CALL displayMatrixInfo()
        CALL init_mat_PASTIX(matPASTIX)

        matK%start = .FALSE.
     ELSE
        CALL build_mat_PASTIX(matPASTIX)
        !#ifdef PARALL
        ! This needs to be redone in parallel (who knows why??)
        CALL check_mat_PASTIX(matPASTIX)
        !#endif
     END IF
     CALL check_mat_PASTIX(matPASTIX)
     CALL anal_mat_PASTIX(matPASTIX, backend_error)
     IF (backend_failed(backend_error, 'PaStiX analysis')) RETURN
     CALL LU_mat_pastix(matPASTIX, backend_error)
     IF (backend_failed(backend_error, 'PaStiX factorization', PASTIX_ERR_UNKNOWN)) RETURN
     CALL solve_mat_PASTIX(matPASTIX, backend_error)
     IF (backend_failed(backend_error, 'PaStiX solve', PASTIX_ERR_UNKNOWN)) RETURN
#else
     IF (backend_failed(-1, 'PASTIX backend is not compiled')) RETURN
#endif
  ELSE IF (lssolver%sollib .EQ. 2) THEN
#ifdef WITH_PSBLAS
     ! Solver dependent part-->PSBLAS
     IF (matK%start) THEN
        CALL displayMatrixInfo()
        CALL init_mat_PSBLAS(matPSBLAS, matK)
        CALL build_mat_PSBLAS(matPSBLAS, matK)
        CALL build_prec_PSBLAS(matPSBLAS)
        CALL fill_vec_PSBLAS(matPSBLAS)
        CALL solve_mat_PSBLAS(matPSBLAS)
        matK%start = .FALSE.
     ELSE
        CALL build_mat_PSBLAS(matPSBLAS, matK)
        CALL build_prec_PSBLAS(matPSBLAS)
        CALL fill_vec_PSBLAS(matPSBLAS)
        CALL solve_mat_PSBLAS(matPSBLAS)
     END IF
#else
     IF (backend_failed(-1, 'PSBLAS backend is not compiled')) RETURN
#endif
  ELSE IF (lssolver%sollib .EQ. 3) THEN
#ifdef WITH_PETSC
     ! Solver dependent part-->PETSC
     IF (matK%start) THEN
        CALL displayMatrixInfo()
        CALL init_mat_PETSC(matPETSC)
        CALL preallocate_matrix_PETSC(matPETSC)
        CALL fill_vec_PETSC(matPETSC)
        CALL build_mat_PETSC(matPETSC)
        IF((iargc() .EQ. 2) .AND. (ir .EQ. 1)) THEN
           CALL extractInitialGuess_PETSC()
        ENDIF
        matK%start = .FALSE.
     ELSE
        CALL init_mat_PETSC(matPETSC)
        CALL fill_vec_PETSC(matPETSC)
        CALL build_mat_PETSC(matPETSC)
        CALL extractInitialGuess_PETSC()
     ENDIF
     CALL solve_mat_PETSC(matPETSC, ir, backend_error)
     IF (backend_failed(backend_error, 'PETSc solve API')) RETURN
     status = petsc_linear_status(last_successful_backend == lssolver%sollib)
     IF (status%outcome /= solve_success) THEN
        CALL discard_failed_solve()
        RETURN
     ENDIF
#else
     IF (backend_failed(-1, 'PETSc backend is not compiled')) RETURN
#endif

  ELSE
     IF (backend_failed(-1, 'Unknown linear solver selection')) RETURN
  ENDIF

  IF (invalid_linear_solution()) RETURN

  !********************************
  ! Store face solution
  !********************************
#ifdef PARALL
  ALLOCATE (aux_sol(matK%n))
  IF (lssolver%sollib .EQ. 1) THEN
#ifdef WITH_PASTIX
     aux_sol = matPASTIX%rhs
#endif
  ELSE IF (lssolver%sollib .EQ. 2) THEN
#ifdef WITH_PSBLAS
     aux_sol = matPSBLAS%x%get_vect()
#endif
  ELSE IF (lssolver%sollib .EQ. 3) THEN
#ifdef WITH_PETSC
     ! each process owns X contiguous elements of the solution vector.
     ! However, we want to each process to own the elements mapped by loc2glob
     ! therefore retrieve the global solution and then remap from global2local using loc2glob
     CALL PETSC_retrieve_array(matPETSC%solPETSC_vec, aux_sol, matK%n)
     CALL MPI_ALLREDUCE(matK%n,total_n, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD, ierr)
     ALLOCATE(aux_sol_glob_petsc(total_n))
     aux_sol_glob_petsc = 0
     counts_recv = 0
     displs = 0

     counts_recv(MPIvar%glob_id+1) = matK%n
     CALL MPI_ALLREDUCE(MPI_IN_PLACE,counts_recv,MPIvar%glob_size, MPI_INT, MPI_SUM, MPI_COMM_WORLD, ierr)

     displs(2:MPIvar%glob_size) = counts_recv(1:MPIvar%glob_size-1)

     DO i = 2,MPIvar%glob_size
        displs(i) = displs(i-1) + displs(i)
     ENDDO

     CALL MPI_Allgatherv(aux_sol,matK%n,MPI_REAL8,aux_sol_glob_petsc,counts_recv, displs, MPI_REAL8, MPI_COMM_WORLD, ierr)
     aux_sol = aux_sol_glob_petsc(matPETSC%loc2glob)
     DEALLOCATE(aux_sol_glob_petsc)

#endif
  ENDIF
#ifdef TOR3D
  ! ********* Parallel 3D ***********
  IF (MPIvar%ntor .GT. 1) THEN
     ntorass = numer%ntor/MPIvar%ntor
  ELSE
     ntorass = numer%ntor
  ENDIF

  Neq = phys%Neq
  Nfl = refElTor%Nfl
  N2d = Mesh%Nelems
  Np2d = refElPol%Nnodes2D
  Nfaces = Mesh%Nfaces
  Nfdir = Mesh%Ndir
  Nghostf = Mesh%nghostfaces
  Nghoste = Mesh%nghostelems
  IF (MPIvar%ntor .GT. 1 .AND. MPIvar%itor .EQ. MPIvar%ntor) THEN
     ct = 0
     dd = 1 + ntorass*(N2D*Np2D+(Nfaces - Nfdir)*Nfl)*Neq
     ddl = 1
     DO i = 1, N2D
        IF (Mesh%ghostelems(i) .EQ. 1) CYCLE
        ct = ct + 1
        indgp = dd + (i - 1)*Np2D*Neq + (/(j, j=0, Np2D*Neq - 1)/)
        indlp = ddl + (ct - 1)*Np2D*Neq + (/(j, j=0, Np2D*Neq - 1)/)
        sol%u_tilde(indgp) = aux_sol(indlp)
     END DO
  END IF
  DO itor = 1, ntorass
     ct = 0
     dd = 1 + (itor - 1)*(N2D*Np2D+(Nfaces - Nfdir)*Nfl)*Neq
     ddl = 1 + (itor - 1)*((N2D-Nghoste)*Np2D+(Nfaces - Nfdir - Nghostf)*Nfl)*Neq
     IF (MPIvar%ntor .GT. 1 .AND. MPIvar%itor .NE. MPIvar%ntor) THEN
        ddl = ddl - (N2D-Nghoste)*Np2d*Neq
     END IF
     DO i = 1, N2D
        IF (Mesh%ghostelems(i) .EQ. 1) CYCLE
        IF (MPIvar%ntor .GT. 1 .AND. itor == 1) CYCLE
        ct = ct + 1
        indgp = dd + (i - 1)*Np2D*Neq + (/(j, j=0, Np2D*Neq - 1)/)
        indlp = ddl + (ct - 1)*Np2D*Neq + (/(j, j=0, Np2D*Neq - 1)/)
        sol%u_tilde(indgp) = aux_sol(indlp)
     END DO
     ct = 0
     dd = dd + (N2D*Np2D)*Neq
     ddl = ddl + ((N2D-Nghoste)*Np2D)*Neq

     DO i = 1, Mesh%Nfaces
        IF (Mesh%ghostfaces(i) .EQ. 1) CYCLE
        ct = ct + 1
        indgt = dd + (i - 1)*Nfl*Neq + (/(j, j=0, Neq*Nfl - 1)/)
        indlt = ddl + (ct - 1)*Nfl*Neq + (/(j, j=0, Neq*Nfl - 1)/)
        sol%u_tilde(indgt) = aux_sol(indlt)
     END DO
  END DO
  IF (MPIvar%ntor .GT. 1 .AND. MPIvar%itor .NE. MPIvar%ntor) THEN
     ct = 0
     dd = 1 + ntorass*(N2D*Np2D+(Nfaces - Nfdir)*Nfl)*Neq
     ddl = 1 + ntorass*((N2D-Nghoste)*Np2D+(Nfaces - Nfdir - Nghostf)*Nfl)*Neq
     ddl = ddl - (N2D-Nghoste)*Np2d*Neq
     DO i = 1, N2D
        IF (Mesh%ghostelems(i) .EQ. 1) CYCLE
        ct = ct + 1
        indgp = dd + (i - 1)*Np2D*Neq + (/(j, j=0, Np2D*Neq - 1)/)
        indlp = ddl + (ct - 1)*Np2D*Neq + (/(j, j=0, Np2D*Neq - 1)/)
        sol%u_tilde(indgp) = aux_sol(indlp)
     END DO
  END IF

#else
  ! ********* Parallel 2D ***********
  ct = 0
  Neq = phys%Neq
  Nfp = Mesh%Nnodesperface
  ! The packed solver vector contains owned unknown faces, not prescribed traces.
  DO i = 1, Mesh%ukf
     IF (Mesh%ghostfaces(i) .EQ. 1) CYCLE
     ct = ct + 1
     indg = (i - 1)*Neq*Nfp + (/(j, j=1, Neq*Nfp)/)
     indl = (ct - 1)*Neq*Nfp + (/(j, j=1, Neq*Nfp)/)
     sol%u_tilde(indg) = aux_sol(indl)
  END DO
#endif

  DEALLOCATE (aux_sol)

#else
  ! ********* Sequential 2D and 3D ***********
  IF (lssolver%sollib .EQ. 1) THEN
#ifdef WITH_PASTIX
     sol%u_tilde(1:matK%n) = matPASTIX%rhs
#else
     WRITE (6, *) "Trying to use PASTIX but compiled without option -DWITH_PASTIX"
     STOP
#endif
  ELSE IF (lssolver%sollib .EQ. 2) THEN
#ifdef WITH_PSBLAS
     sol%u_tilde(1:matK%n) = matPSBLAS%x%get_vect()
#else
     WRITE (6, *) "Trying to use PSBLAS but compiled without option -DWITH_PSBLAS"
     STOP
#endif
  ELSE IF (lssolver%sollib .EQ. 3) THEN
#ifdef WITH_PETSC
     ALLOCATE (aux_sol(matK%n))
     CALL PETSC_retrieve_array(matPETSC%solPETSC_vec, aux_sol, matK%n)
     sol%u_tilde(1:matK%n) = aux_sol
     DEALLOCATE(aux_sol)
#else
     WRITE (6, *) "Trying to use PETSC but compiled without option -DWITH_PETSC"
     STOP
#endif
  END IF
#endif

#ifdef WITH_PASTIX
  !********************************
  ! Check accuracy of the solution
  !********************************
  IF (check_error_amplification) THEN
     IF (.NOT. ASSOCIATED(u_tilde_check)) THEN
        ERROR STOP 'Missing saved trace solution for error-amplification check'
     ENDIF

     ! make a copy of sol%u_tilde
     ALLOCATE(u_tilde_exact(SIZE(sol%u_tilde)))
     u_tilde_exact = 0.
     u_tilde_exact = sol%u_tilde

     ! use the perturbed rhs
     matPASTIX%rhs = rhspert

     ! solve again..
     CALL solve_mat_PASTIX(matPASTIX, backend_error)
     IF (backend_failed(backend_error, 'PaStiX perturbed solve', PASTIX_ERR_UNKNOWN)) RETURN
     IF (invalid_linear_solution()) RETURN

     ! store the perturbed face solution in sol%u_tilde
     sol%u_tilde = u_tilde_check
     CALL storeFaceSolution()


#ifdef PARALL
     DO i = 1, Mesh%ukf
        IF (Mesh%ghostfaces(i) .EQ. 1) CYCLE
        indg = (i - 1)*Neq*Nfp + (/(j, j=1, Neq*Nfp)/)
        errsol = MAX(errsol, MAXVAL(ABS(u_tilde_exact(indg) - sol%u_tilde(indg))))
     END DO
#else
     DO i = 1, matPASTIX%n
        errsol = MAX(errsol, ABS(u_tilde_exact(i) - sol%u_tilde(i)))
     ENDDO
#endif
     errsol = errsol/pertamp
#ifdef PARALL
     CALL MPI_ALLREDUCE(MPI_IN_PLACE, errsol, 1, MPI_REAL8, MPI_MAX, MPI_COMM_WORLD, ierr)
#endif
     IF (MPIvar%glob_id .EQ. 0) THEN
        WRITE (6, *) "ERROR AMPLIFICATION: ", errsol
     ENDIF
     DEALLOCATE (rhspert)
     ! swap back
     sol%u_tilde = u_tilde_exact
     DEALLOCATE(u_tilde_exact)
     DEALLOCATE(u_tilde_check)
  END IF
#endif

  !**********************************************
  ! Deallocate matK
  !**********************************************
  last_successful_backend = lssolver%sollib
  CALL free_mat()

  !**********************************************
  ! MPI communications
  !**********************************************


#ifdef PARALL
  IF (utils%timing) THEN
     CALL cpu_TIME(timing%tps2)
     CALL system_CLOCK(timing%cks2, timing%clock_rate2)
  END IF
  CALL exchangeSol()

  IF (utils%timing) THEN
     CALL cpu_TIME(timing%tpe2)
     CALL system_CLOCK(timing%cke2, timing%clock_rate2)
     timing%runtcom = timing%runtcom + (timing%cke2 - timing%cks2)/REAL(timing%clock_rate2)
     timing%cputcom = timing%cputcom + timing%tpe2 - timing%tps2
  END IF
#endif


  !#ifdef PARALL
  !if (MPIvar%ntor>1) then
  !call HDF5_save_vector(sol%u_tilde,'u_tilde_par_ptor')
  !call MPI_BARRIER(MPI_COMM_WORLD, ierr)
  !stop
  !else
  !call HDF5_save_vector(sol%u_tilde,'u_tilde_par')
  !call MPI_BARRIER(MPI_COMM_WORLD, ierr)
  !stop
  !end if
  !#else
  !call HDF5_save_vector(sol%u_tilde,'u_tilde_seq')
  !stop
  !#endif

  IF (utils%timing) THEN
     CALL cpu_TIME(timing%tpe1)
     CALL system_CLOCK(timing%cke1, timing%clock_rate1)
     timing%runtglb = timing%runtglb + (timing%cke1 - timing%cks1)/REAL(timing%clock_rate1)
     timing%cputglb = timing%cputglb + timing%tpe1 - timing%tps1
#ifdef PARALL
     ! Take out the communication time from the solve time
     timing%runtglb = timing%runtglb -(timing%cke2 - timing%cks2)/REAL(timing%clock_rate2)
     timing%cputglb = timing%cputglb - (timing%tpe2 - timing%tps2)
#endif
  END IF

CONTAINS

#ifdef WITH_PETSC
  FUNCTION petsc_linear_status(previous_success) RESULT(result)
    LOGICAL, INTENT(IN) :: previous_success
    TYPE(solver_status_t) :: result
    INTEGER :: pc_reason, mumps_info(2)

    result = petsc_convergence_status(matPETSC%convergedReason)
    IF (matPETSC%convergedReason /= -11) RETURN
    CALL get_petsc_pc_failure(pc_reason,mumps_info)
    ! A rank with no local error must not mask another rank's specific cause.
    result = solver_status_t()
    IF (mumps_info(1) /= 0) THEN
       result = petsc_pc_failure_status(pc_reason,previous_success,mumps_info)
    ELSEIF (pc_reason /= 0) THEN
       result = petsc_pc_failure_status(pc_reason,previous_success)
    ENDIF
    CALL agree_solver_status(result)
    IF (result%outcome == solve_success) result = petsc_pc_failure_status(0,previous_success)
  END FUNCTION petsc_linear_status
#endif

  LOGICAL FUNCTION backend_failed(code, stage, unspecified_error) RESULT(failed)
    INTEGER, INTENT(IN) :: code
    CHARACTER(LEN=*), INTENT(IN) :: stage
    INTEGER, OPTIONAL, INTENT(IN) :: unspecified_error

    status = solver_status_t()
    IF (code /= 0) THEN
       status = solver_status_t(solve_fatal, code, stage)
       IF (PRESENT(unspecified_error)) THEN
          IF (code == unspecified_error .AND. last_successful_backend == lssolver%sollib) status%outcome = solve_retry
       ENDIF
    ENDIF
    CALL agree_solver_status(status)
    failed = status%outcome /= solve_success
    IF (failed) CALL discard_failed_solve()
  END FUNCTION backend_failed

  LOGICAL FUNCTION invalid_linear_solution() RESULT(failed)
    LOGICAL :: finite
#ifdef WITH_PETSC
    REAL*8, ALLOCATABLE :: values(:)
#endif

    finite = .TRUE.
    SELECT CASE (lssolver%sollib)
    CASE (1)
#ifdef WITH_PASTIX
       finite = finite_solver_values(matPASTIX%rhs)
#endif
    CASE (2)
#ifdef WITH_PSBLAS
       finite = finite_solver_values(matPSBLAS%x%get_vect())
#endif
    CASE (3)
#ifdef WITH_PETSC
       ALLOCATE(values(matK%n))
       CALL PETSC_retrieve_array(matPETSC%solPETSC_vec, values, matK%n)
       finite = finite_solver_values(values)
#endif
    END SELECT
    status = solver_status_t()
    IF (.NOT. finite) status = solver_status_t(solve_retry, 0, 'Nonfinite linear solution')
    CALL agree_solver_status(status)
    failed = status%outcome /= solve_success
    IF (failed) CALL discard_failed_solve()
  END FUNCTION invalid_linear_solution

  SUBROUTINE discard_failed_solve()
    IF (ASSOCIATED(u_tilde_check)) THEN
       sol%u_tilde = u_tilde_check
       DEALLOCATE(u_tilde_check)
    ENDIF
    ! Detach backend views before freeing the matrix/RHS they reference.
    IF (.NOT. matK%start) THEN
       SELECT CASE (lssolver%sollib)
       CASE (1)
#ifdef WITH_PASTIX
          CALL terminate_mat_PASTIX()
#endif
       CASE (2)
#ifdef WITH_PSBLAS
          CALL terminate_PSBLAS()
#endif
       CASE (3)
#ifdef WITH_PETSC
          CALL terminate_PETSC()
#endif
       END SELECT
    ENDIF
    matK%start = .TRUE.
    CALL free_mat()
  END SUBROUTINE discard_failed_solve

  SUBROUTINE storeFaceSolution

#ifdef PARALL
#ifdef WITH_PETSC
    INTEGER               :: total_n = 0, counts_recv(MPIvar%glob_size), displs(MPIvar%glob_size)
    REAL*8, ALLOCATABLE   :: aux_sol_glob_petsc(:)
#endif
#endif
#ifdef PARALL
    ALLOCATE(aux_sol(matK%n))
    IF (lssolver%sollib .EQ. 1) THEN
#ifdef WITH_PASTIX
       aux_sol = matPASTIX%rhs
#endif
    ELSE IF (lssolver%sollib .EQ. 2) THEN
#ifdef WITH_PSBLAS
       aux_sol = matPSBLAS%x%get_vect()
#endif
    ELSE IF (lssolver%sollib .EQ. 3) THEN
#ifdef WITH_PETSC
       ! each process owns X contiguous elements of the solution vector.
       ! However, we want to each process to own the elements mapped by loc2glob
       ! therefore retrieve the global solution and then remap from global2local using loc2glob
       CALL PETSC_retrieve_array(matPETSC%solPETSC_vec, aux_sol, matK%n)
       CALL MPI_ALLREDUCE(matK%n,total_n, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD, ierr)
       ALLOCATE(aux_sol_glob_petsc(total_n))
       aux_sol_glob_petsc = 0
       counts_recv = 0
       displs = 0

       counts_recv(MPIvar%glob_id+1) = matK%n
       CALL MPI_ALLREDUCE(MPI_IN_PLACE,counts_recv,MPIvar%glob_size, MPI_INT, MPI_SUM, MPI_COMM_WORLD, ierr)

       displs(2:MPIvar%glob_size) = counts_recv(1:MPIvar%glob_size-1)

       DO i = 2,MPIvar%glob_size
          displs(i) = displs(i-1) + displs(i)
       ENDDO

       CALL MPI_Allgatherv(aux_sol,matK%n,MPI_REAL8,aux_sol_glob_petsc,counts_recv, displs, MPI_REAL8, MPI_COMM_WORLD, ierr)
       aux_sol = aux_sol_glob_petsc(matPETSC%loc2glob)
       DEALLOCATE(aux_sol_glob_petsc)

#endif
    ENDIF
#ifdef TOR3D
    ! ********* Parallel 3D ***********
    IF (MPIvar%ntor .GT. 1) THEN
       ntorass = numer%ntor/MPIvar%ntor
    ELSE
       ntorass = numer%ntor
    ENDIF

    Neq = phys%Neq
    Nfl = refElTor%Nfl
    N2d = Mesh%Nelems
    Np2d = refElPol%Nnodes2D
    Nfaces = Mesh%Nfaces
    Nfdir = Mesh%Ndir
    Nghostf = Mesh%nghostfaces
    Nghoste = Mesh%nghostelems
    IF (MPIvar%ntor .GT. 1 .AND. MPIvar%itor .EQ. MPIvar%ntor) THEN
       ct = 0
       dd = 1 + ntorass*(N2D*Np2D+(Nfaces - Nfdir)*Nfl)*Neq
       ddl = 1
       DO i = 1, N2D
          IF (Mesh%ghostelems(i) .EQ. 1) CYCLE
          ct = ct + 1
          indgp = dd + (i - 1)*Np2D*Neq + (/(j, j=0, Np2D*Neq - 1)/)
          indlp = ddl + (ct - 1)*Np2D*Neq + (/(j, j=0, Np2D*Neq - 1)/)
          sol%u_tilde(indgp) = aux_sol(indlp)
       END DO
    END IF
    DO itor = 1, ntorass
       ct = 0
       dd = 1 + (itor - 1)*(N2D*Np2D+(Nfaces - Nfdir)*Nfl)*Neq
       ddl = 1 + (itor - 1)*((N2D-Nghoste)*Np2D+(Nfaces - Nfdir - Nghostf)*Nfl)*Neq
       IF (MPIvar%ntor .GT. 1 .AND. MPIvar%itor .NE. MPIvar%ntor) THEN
          ddl = ddl - (N2D-Nghoste)*Np2d*Neq
       END IF
       DO i = 1, N2D
          IF (Mesh%ghostelems(i) .EQ. 1) CYCLE
          IF (MPIvar%ntor .GT. 1 .AND. itor == 1) CYCLE
          ct = ct + 1
          indgp = dd + (i - 1)*Np2D*Neq + (/(j, j=0, Np2D*Neq - 1)/)
          indlp = ddl + (ct - 1)*Np2D*Neq + (/(j, j=0, Np2D*Neq - 1)/)
          sol%u_tilde(indgp) = aux_sol(indlp)
       END DO
       ct = 0
       dd = dd + (N2D*Np2D)*Neq
       ddl = ddl + ((N2D-Nghoste)*Np2D)*Neq

       DO i = 1, Mesh%Nfaces
          IF (Mesh%ghostfaces(i) .EQ. 1) CYCLE
          ct = ct + 1
          indgt = dd + (i - 1)*Nfl*Neq + (/(j, j=0, Neq*Nfl - 1)/)
          indlt = ddl + (ct - 1)*Nfl*Neq + (/(j, j=0, Neq*Nfl - 1)/)
          sol%u_tilde(indgt) = aux_sol(indlt)
       END DO
    END DO
    IF (MPIvar%ntor .GT. 1 .AND. MPIvar%itor .NE. MPIvar%ntor) THEN
       ct = 0
       dd = 1 + ntorass*(N2D*Np2D+(Nfaces - Nfdir)*Nfl)*Neq
       ddl = 1 + ntorass*((N2D-Nghoste)*Np2D+(Nfaces - Nfdir - Nghostf)*Nfl)*Neq
       ddl = ddl - (N2D-Nghoste)*Np2d*Neq
       DO i = 1, N2D
          IF (Mesh%ghostelems(i) .EQ. 1) CYCLE
          ct = ct + 1
          indgp = dd + (i - 1)*Np2D*Neq + (/(j, j=0, Np2D*Neq - 1)/)
          indlp = ddl + (ct - 1)*Np2D*Neq + (/(j, j=0, Np2D*Neq - 1)/)
          sol%u_tilde(indgp) = aux_sol(indlp)
       END DO
    END IF

#else
    ! ********* Parallel 2D ***********
    ct = 0
    Neq = phys%Neq
    Nfp = Mesh%Nnodesperface
    DO i = 1, Mesh%ukf
       IF (Mesh%ghostfaces(i) .EQ. 1) CYCLE
       ct = ct + 1
       indg = (i - 1)*Neq*Nfp + (/(j, j=1, Neq*Nfp)/)
       indl = (ct - 1)*Neq*Nfp + (/(j, j=1, Neq*Nfp)/)
       sol%u_tilde(indg) = aux_sol(indl)
    END DO
#endif

    DEALLOCATE (aux_sol)

#else
    ! ********* Sequential 2D and 3D ***********
    IF (lssolver%sollib .EQ. 1) THEN
#ifdef WITH_PASTIX
       sol%u_tilde(1:matK%n) = matPASTIX%rhs
#else
       WRITE (6, *) "Trying to use PASTIX but compiled without option -DWITH_PASTIX"
       STOP
#endif
    ELSE IF (lssolver%sollib .EQ. 2) THEN
#ifdef WITH_PSBLAS
       sol%u_tilde(1:matK%n) = matPSBLAS%x%get_vect()
#else
       WRITE (6, *) "Trying to use PSBLAS but compiled without option -DWITH_PSBLAS"
       STOP
#endif
    ELSE IF (lssolver%sollib .EQ. 3) THEN
#ifdef WITH_PETSC
       ALLOCATE (aux_sol(matK%n))
       CALL PETSC_retrieve_array(matPETSC%solPETSC_vec, aux_sol, matK%n)
       sol%u_tilde(1:matK%n) = aux_sol
       DEALLOCATE(aux_sol)
#else
       WRITE (6, *) "Trying to use PETSC but compiled without option -DWITH_PETSC"
       STOP
#endif
    ENDIF
#endif
  ENDSUBROUTINE storeFaceSolution
#ifdef WITH_PETSC
  SUBROUTINE extractInitialGuess_PETSC()
#ifdef PARALL
    INTEGER               :: total_n = 0, counts_recv(MPIvar%glob_size), displs(MPIvar%glob_size)
    REAL*8, ALLOCATABLE   :: aux_sol_glob_petsc(:)

    IF(matK%start) THEN

#ifdef TOR3D
       ! ********* Parallel 3D ***********
       IF (MPIvar%ntor .GT. 1) THEN
          ntorass = numer%ntor/MPIvar%ntor
       ELSE
          ntorass = numer%ntor
       ENDIF

       Neq = phys%Neq
       Nfl = refElTor%Nfl
       N2d = Mesh%Nelems
       Np2d = refElPol%Nnodes2D
       Nfaces = Mesh%Nfaces
       Nfdir = Mesh%Ndir
       Nghostf = Mesh%nghostfaces
       Nghoste = Mesh%nghostelems

       IF (MPIvar%ntor .GT. 1 .AND. MPIvar%itor .EQ. MPIvar%ntor) THEN
          ct = 0
          dd = 1 + ntorass*(N2D*Np2D+(Nfaces - Nfdir)*Nfl)*Neq
          ddl = 1
          DO i = 1, N2D
             IF (Mesh%ghostelems(i) .EQ. 1) CYCLE
             ct = ct + 1
             indgp = dd + (i - 1)*Np2D*Neq + (/(j, j=0, Np2D*Neq - 1)/)
             indlp = ddl + (ct - 1)*Np2D*Neq + (/(j, j=0, Np2D*Neq - 1)/)
             sol%u_tilde0(indlp) = sol%u_tilde(indgp)
          END DO
       END IF

       DO itor = 1, ntorass
          ct = 0
          dd = 1 + (itor - 1)*(N2D*Np2D+(Nfaces - Nfdir)*Nfl)*Neq
          ddl = 1 + (itor - 1)*((N2D-Nghoste)*Np2D+(Nfaces - Nfdir - Nghostf)*Nfl)*Neq

          IF (MPIvar%ntor .GT. 1 .AND. MPIvar%itor .NE. MPIvar%ntor) THEN
             ddl = ddl - (N2D-Nghoste)*Np2d*Neq
          END IF

          DO i = 1, N2D
             IF (Mesh%ghostelems(i) .EQ. 1) CYCLE
             IF (MPIvar%ntor .GT. 1 .AND. itor == 1) CYCLE
             ct = ct + 1
             indgp = dd + (i - 1)*Np2D*Neq + (/(j, j=0, Np2D*Neq - 1)/)
             indlp = ddl + (ct - 1)*Np2D*Neq + (/(j, j=0, Np2D*Neq - 1)/)
             sol%u_tilde0(indlp) = sol%u_tilde(indgp)
          END DO
          ct = 0
          dd = dd + (N2D*Np2D)*Neq
          ddl = ddl + ((N2D-Nghoste)*Np2D)*Neq

          DO i = 1, Mesh%Nfaces
             IF (Mesh%ghostfaces(i) .EQ. 1) CYCLE
             ct = ct + 1
             indgt = dd + (i - 1)*Nfl*Neq + (/(j, j=0, Neq*Nfl - 1)/)
             indlt = ddl + (ct - 1)*Nfl*Neq + (/(j, j=0, Neq*Nfl - 1)/)
             sol%u_tilde0(indlt) = sol%u_tilde(indgt)
          END DO
       END DO
       IF (MPIvar%ntor .GT. 1 .AND. MPIvar%itor .NE. MPIvar%ntor) THEN
          ct = 0
          dd = 1 + ntorass*(N2D*Np2D+(Nfaces - Nfdir)*Nfl)*Neq
          ddl = 1 + ntorass*((N2D-Nghoste)*Np2D+(Nfaces - Nfdir - Nghostf)*Nfl)*Neq
          ddl = ddl - (N2D-Nghoste)*Np2d*Neq
          DO i = 1, N2D
             IF (Mesh%ghostelems(i) .EQ. 1) CYCLE
             ct = ct + 1
             indgp = dd + (i - 1)*Np2D*Neq + (/(j, j=0, Np2D*Neq - 1)/)
             indlp = ddl + (ct - 1)*Np2D*Neq + (/(j, j=0, Np2D*Neq - 1)/)
             sol%u_tilde0(indlp) = sol%u_tilde(indgp)
          END DO
       END IF

#else
       ! ********* Parallel 2D ***********
       ct = 0
       Neq = phys%Neq
       Nfp = Mesh%Nnodesperface
       DO i = 1, Mesh%ukf
          IF (Mesh%ghostfaces(i) .EQ. 1) CYCLE
          ct = ct + 1
          indg = (i - 1)*Neq*Nfp + (/(j, j=1, Neq*Nfp)/)
          indl = (ct - 1)*Neq*Nfp + (/(j, j=1, Neq*Nfp)/)
          sol%u_tilde0(indl) = sol%u_tilde(indg)
       END DO
#endif
    ENDIF

    IF (lssolver%sollib .EQ. 3) THEN
#ifdef WITH_PETSC
       CALL MPI_ALLREDUCE(matK%n,total_n, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD, ierr)
       ALLOCATE(aux_sol_glob_petsc(total_n))
       aux_sol_glob_petsc = 0
       counts_recv = 0
       displs = 0

       aux_sol_glob_petsc(matPETSC%loc2glob) = sol%u_tilde0
       counts_recv(MPIvar%glob_id+1) = matK%n

       CALL MPI_ALLREDUCE(MPI_IN_PLACE,counts_recv,MPIvar%glob_size, MPI_INT, MPI_SUM, MPI_COMM_WORLD, ierr)
       displs(2:MPIvar%glob_size) = counts_recv(1:MPIvar%glob_size-1)

       DO i = 2,MPIvar%glob_size
          displs(i) = displs(i-1) + displs(i)
       ENDDO

       CALL MPI_ALLREDUCE(MPI_IN_PLACE,aux_sol_glob_petsc,total_n, MPI_REAL8, MPI_SUM, MPI_COMM_WORLD, ierr)

       CALL PETSC_set_array(matPETSC%solPETSC_vec,aux_sol_glob_petsc(displs(MPIvar%glob_id+1)+1:displs(MPIvar%glob_id+1)+matK%n),matK%n)

       DEALLOCATE(aux_sol_glob_petsc)

#else
       WRITE (6, *) "Trying to use PETSC but compiled without option -DWITH_PETSC"
       STOP
#endif
    ENDIF
#else
    ! ********* Sequential 2D and 3D ***********
    IF (lssolver%sollib .EQ. 3) THEN
#ifdef WITH_PETSC
       sol%u_tilde0 = sol%u_tilde(1:matK%n)
       CALL PETSC_set_array(matPETSC%solPETSC_vec,sol%u_tilde0,matK%n)
#else
       WRITE (6, *) "Trying to use PETSC but compiled without option -DWITH_PETSC"
       STOP
#endif
    ENDIF
#endif

  ENDSUBROUTINE extractInitialGuess_PETSC
#endif

  SUBROUTINE displayMatrixInfo
    WRITE (6, *) " "
    WRITE (6, '(" *", 41("*"), "**")')
    WRITE (6, '(" *", 2X,  "Linear system size : ", I12, 6X, " *")') MatK%n
    WRITE (6, '(" *", 2X,  "Number of nnz      : ", I12, 6X, " *")') MatK%nnz
    WRITE (6, '(" *", 41("*"), "**")')
    WRITE (6, *) " "
  ENDSUBROUTINE displayMatrixInfo

ENDSUBROUTINE solve_global_system

END MODULE global_system_solver

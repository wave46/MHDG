PROGRAM test_exchange_domain
  USE globals
  USE Main_utils, ONLY: limit_species_trial, update_dumpnr, ir, check_temperature_exchange_domain, check_newton_convergence, &
       next_newton_iteration, newton_mesh_refinement_requested, max_osc, &
       newton_candidate_is_acceptable, handle_newton_result, newton_result_t, solve_nonlinear_system, &
       physical_iterate_valid, physical_solution_is_admissible, seed_divergence_checkpoint, divergence_checkpoint_available, &
       divergence_refinements, uiter, uiter_best, qiter_best, errNR, nb_args
  USE solver_status, ONLY: solver_status_t, solve_success, solve_retry
  USE MPI_OMP, ONLY: init_MPI_OMP, MPIvar
  USE mpi, ONLY: MPI_FINALIZE
  USE, INTRINSIC :: ieee_arithmetic, ONLY: ieee_value, ieee_quiet_nan, ieee_positive_inf
  IMPLICIT NONE
  INTEGER :: ierr

  CALL init_MPI_OMP()
  phys%neq=5
  phys%idx_rhon_eq=5
  Mesh%Nelems=1
  Mesh%Nnodesperelem=2
  refElPol%Ngauss2d=1
  ALLOCATE(refElPol%N2D(1,2),sol%u(10),sol%q(20),sol%u_tilde(10),sol%u0(10,1),uiter(10))
#ifdef PARALL
  ALLOCATE(Mesh%ghostElems(1))
  Mesh%ghostElems=0
#endif
  sol%q=0.d0;sol%u_tilde=1.d0
  numer%check_neutral_positivity=.TRUE.
  numer%dumpnr=1.d0;numer%dumpnr_min=1.d0;numer%dumpnr_max=1.d0
  numer%dumpnr_n0=0.d0;numer%dumpnr_width=1.d0
  numer%nrp=2;numer%tNR=1.d-4;numer%div=1.d3
  switch%saveNR=.FALSE.;switch%transport_1d=.FALSE.
  refElPol%N2D(1,:)=[.5d0,.5d0]

  CALL check_backtrack_floor()
  CALL check_neutral_trials()
  CALL check_consecutive_backtracks()
  CALL check_refinement_numbering()
  CALL check_single_species_undershoots()
  CALL check_invalid_states()
  CALL check_nonfinite_states()
  CALL check_bootstrap_policy()
  CALL check_gauss_interpolation()
  CALL check_driver_domain_failure()
  IF(MPIvar%glob_id==0)WRITE(*,*)'Exchange domain: undershoots, bootstrap policy, Gauss checkpoints and Newton recovery routing PASS'
  CALL MPI_FINALIZE(ierr)

CONTAINS

  SUBROUTINE check_backtrack_floor()
    TYPE(solver_status_t) :: status
    REAL*8 :: previous(10), trial(10), alpha
    CALL set_uniform_state(state(1.d0,0.d0,1.d0,1.d0))
    previous=sol%u
    trial=previous
    refElPol%N2D(1,:)=[2.d0,-1.d0]
    ! A single rank has positive nodes but an electron-energy zero at alpha=1/8.
    IF (MPIvar%glob_id==MPIvar%glob_size-1) trial(9)=9.d0
    alpha=1.d0
    numer%newton_backtrack_min=.1d0
    CALL limit_species_trial(previous,trial,alpha,status)
    IF (alpha/=.1d0 .OR. status%outcome/=solve_success) ERROR STOP 'admissible exact damping floor skipped'
    alpha=.05d0
    CALL limit_species_trial(previous,trial,alpha,status)
    IF (alpha/=.05d0 .OR. status%outcome/=solve_success) ERROR STOP 'small scheduled damping changed'
    alpha=1.d0
    numer%newton_backtrack_min=.15d0
    CALL limit_species_trial(previous,trial,alpha,status)
    IF (alpha/=.15d0 .OR. status%outcome/=solve_retry) ERROR STOP 'inadmissible floor accepted'
    numer%newton_backtrack_min=.1d0
    refElPol%N2D(1,:)=[.5d0,.5d0]
  END SUBROUTINE check_backtrack_floor

  SUBROUTINE check_neutral_trials()
    TYPE(solver_status_t) :: status
    REAL*8 :: previous(10),trial(10),alpha
    INTEGER :: sample
    CALL set_uniform_state(state(1.d0,0.d0,1.d0,1.d0))
    previous=sol%u
    DO sample=1,2
       trial=previous
       IF (sample==1) THEN
          ! Negative node with a positive volume value.
          refElPol%N2D(1,:)=[.5d0,.5d0]
          IF (MPIvar%glob_id==MPIvar%glob_size-1) trial(5)=-.05d0
       ELSE
          ! Positive nodes with a negative volume value.
          refElPol%N2D(1,:)=[2.d0,-1.d0]
          IF (MPIvar%glob_id==MPIvar%glob_size-1) trial(10)=.25d0
       ENDIF
       sol%u=trial
       numer%check_neutral_positivity=.TRUE.
       IF (physical_solution_is_admissible(trial)) ERROR STOP 'invalid neutral checkpoint accepted'
       time%legacy_input=.TRUE.; switch%steady=.TRUE.
       IF (newton_candidate_is_acceptable(.FALSE.)) ERROR STOP 'bootstrap bypassed strict neutrals'
       alpha=1.d0
       CALL limit_species_trial(previous,trial,alpha,status)
       IF (status%outcome/=solve_success.OR.alpha/=.5d0) ERROR STOP 'invalid neutral trial accepted'
       IF (.NOT.physical_solution_is_admissible(.5d0*(previous+trial))) ERROR STOP 'damped neutral checkpoint rejected'
       numer%check_neutral_positivity=.FALSE.
       IF (.NOT.physical_solution_is_admissible(trial)) ERROR STOP 'relaxed neutral checkpoint rejected'
       alpha=1.d0
       CALL limit_species_trial(previous,trial,alpha,status)
       IF (status%outcome/=solve_success.OR.alpha/=1.d0) ERROR STOP 'relaxed neutral trial damped'
    ENDDO
    numer%check_neutral_positivity=.TRUE.
    refElPol%N2D(1,:)=[.5d0,.5d0]
    ! A neutral-only undershoot that needs less than the damping floor requests recovery.
    trial=previous
    IF (MPIvar%glob_id==MPIvar%glob_size-1) trial(5)=-2.d0
    alpha=1.d0
    CALL limit_species_trial(previous,trial,alpha,status)
    IF (status%outcome/=solve_retry.OR.alpha/=numer%newton_backtrack_min) ERROR STOP 'neutral trial bypassed damping floor'
    sol%u=previous
  END SUBROUTINE check_neutral_trials

  SUBROUTINE check_consecutive_backtracks()
    TYPE(solver_status_t) :: status
    REAL*8 :: previous(10), trial(10), scheduled, expected
    INTEGER :: step

    CALL set_uniform_state(state(1.d0,0.d0,1.d0,1.d0))
    previous=sol%u
    numer%dumpnr_min=.5d0
    numer%dumpnr_max=1.d0
    numer%dumpnr_n0=2.d0
    DO step=1,3
       ir=step
       CALL update_dumpnr()
       scheduled=.75d0+.25d0*TANH(REAL(step-2,8))
       trial=previous
       trial(4::5)=previous(4::5)+.1d0
       expected=scheduled
       IF (step<=2) THEN
          ! Raise momentum on one rank until the scheduled trial has negative
          ! ion thermal energy. Half the scheduled increment stays physical.
          IF (MPIvar%glob_id==MPIvar%glob_size-1) &
               trial(2::5)=previous(2::5)+(1.6d0-previous(2::5))/scheduled
          expected=.5d0*scheduled
       ENDIF
       CALL limit_species_trial(previous,trial,numer%dumpnr,status)
       IF (status%outcome/=solve_success .OR. ABS(numer%dumpnr-expected)>1.d-14) &
            ERROR STOP 'consecutive species backtracks lost the Newton schedule'
       previous=(1.d0-numer%dumpnr)*previous+numer%dumpnr*trial
    ENDDO
  END SUBROUTINE check_consecutive_backtracks

  SUBROUTINE check_refinement_numbering()
    INTEGER :: step
    numer%dumpnr_min=.5d0
    numer%dumpnr_max=1.d0
    numer%dumpnr_n0=2.d0
    adapt%adaptivity=.TRUE.
    adapt%NR_adapt=.TRUE.
    adapt%freq_NR_adapt=5
    adapt%osc_adapt=.TRUE.
    adapt%osc_tol=-3.d0
    max_osc=-100.d0
    ir=5
    IF (.NOT.newton_mesh_refinement_requested()) ERROR STOP 'scheduled NR refinement skipped'
    IF (next_newton_iteration(.TRUE.)/=1) ERROR STOP 'restart refinement did not reset NR'
    ir=next_newton_iteration(.FALSE.)
    CALL update_dumpnr()
    IF (ir/=6 .OR. ABS(numer%dumpnr-(.75d0+.25d0*TANH(4.d0)))>1.d-14) &
         ERROR STOP 'scheduled refinement must continue NR numbering and damping'

    max_osc=-2.d0
    DO step=4,5
       ir=step
       IF (.NOT.newton_mesh_refinement_requested()) ERROR STOP 'oscillation refinement skipped'
       IF (next_newton_iteration(.FALSE.)/=1) ERROR STOP 'oscillation recovery must restart NR, even on a scheduled iteration'
    ENDDO
    ir=next_newton_iteration(.FALSE.)
    CALL update_dumpnr()
    IF (ABS(numer%dumpnr-(.75d0+.25d0*TANH(-1.d0)))>1.d-14) ERROR STOP 'oscillation recovery lost step-1 damping'
    numer%dumpnr_min=1.d0
    numer%dumpnr_n0=0.d0
    CALL update_dumpnr()
  END SUBROUTINE check_refinement_numbering

  SUBROUTINE check_single_species_undershoots()
    CALL set_uniform_state(state(1.d0,0.d0,2.d0,-.1d0))
    CALL expect_status(solve_success,'negative electron temperature with positive total')
    CALL set_uniform_state(state(1.d0,0.d0,-.1d0,2.d0))
    CALL expect_status(solve_success,'negative ion temperature with positive total')
  END SUBROUTINE check_single_species_undershoots

  SUBROUTINE check_invalid_states()
    CALL expect_collective_rejection(state(0.d0,0.d0,1.d0,1.d0),'zero density')
    CALL expect_collective_rejection(state(-1.d0,0.d0,1.d0,1.d0),'negative density')
    CALL expect_collective_rejection(state(1.d0,0.d0,-.1d0,-.2d0),'both species negative')
    CALL expect_collective_rejection(state(1.d0,0.d0,-1.d0,1.d0),'zero thermal sum')
    CALL expect_collective_rejection(state(1.d0,0.d0,-1.d0,.2d0),'negative thermal sum')
    CALL expect_collective_rejection(state(1.d0,3.d0,-.1d0,-.2d0),'negative thermal sum despite positive ion total energy')
  END SUBROUTINE check_invalid_states

  SUBROUTINE check_nonfinite_states()
    REAL*8 :: U(5)

    U=state(1.d0,0.d0,1.d0,1.d0)
    U(3)=ieee_value(0.d0,ieee_positive_inf)
    CALL expect_collective_rejection(U,'infinite ion energy')
    U=state(1.d0,0.d0,1.d0,1.d0)
    U(4)=ieee_value(0.d0,ieee_quiet_nan)
    CALL expect_collective_rejection(U,'NaN electron energy')
  END SUBROUTINE check_nonfinite_states

  SUBROUTINE expect_collective_rejection(U,label)
    REAL*8, INTENT(IN) :: U(5)
    CHARACTER(*), INTENT(IN) :: label

    CALL set_uniform_state(state(1.d0,0.d0,1.d0,1.d0))
    ! Only one rank is invalid; its rejection must reach every rank.
    IF(MPIvar%glob_id==MPIvar%glob_size-1)CALL set_uniform_state(U)
    CALL expect_status(solve_retry,label)
    CALL set_uniform_state(state(1.d0,0.d0,1.d0,1.d0))
    CALL expect_status(solve_success,'valid state after '//label)
  END SUBROUTINE expect_collective_rejection

  SUBROUTINE check_gauss_interpolation()
    TYPE(solver_status_t) :: status

    adapt%adaptivity=.TRUE.;adapt%div_adapt=.TRUE.
    refElPol%N2D(1,:)=[.5d0,.5d0]
    CALL set_uniform_state(state(1.d0,0.d0,1.d0,1.d0))
    CALL seed_divergence_checkpoint()
    IF(.NOT.divergence_checkpoint_available)ERROR STOP 'valid Gauss checkpoint rejected'
    ! Positive nodal thermal energies can extrapolate to a negative Gauss state.
    refElPol%N2D(1,:)=[2.d0,-1.d0]
    sol%u=[1.d0,0.d0,.1d0,.2d0,.1d0,1.d0,0.d0,.1d0,2.d0,.1d0]
    CALL expect_status(solve_retry,'positive nodes with invalid Gauss state')
    CALL seed_divergence_checkpoint()
    IF(divergence_checkpoint_available)ERROR STOP 'unevaluable Gauss state seeded checkpoint'
    CALL check_temperature_exchange_domain(status)
    IF(status%outcome/=solve_retry)ERROR STOP 'invalid candidate bypassed source-domain gate'
    refElPol%N2D(1,:)=[.5d0,.5d0]
  END SUBROUTINE check_gauss_interpolation

  SUBROUTINE check_bootstrap_policy()
    TYPE(solver_status_t) :: status
    TYPE(newton_result_t) :: result
    REAL*8 :: retained(10)

    time%legacy_input=.TRUE.;switch%steady=.FALSE.;switch%psdtime=.FALSE.
    switch%ME=.FALSE.;nb_args=1
    adapt%adaptivity=.FALSE.;adapt%div_adapt=.FALSE.
    CALL set_uniform_state(state(1.d0,0.d0,2.d0,-.1d0))
    uiter=sol%u
    CALL check_newton_convergence(status)
    IF(status%outcome/=solve_success.OR.errNR/=0.d0)ERROR STOP 'evaluable zero-update trial rejected'
    IF(physical_iterate_valid)ERROR STOP 'disabled recovery hid negative temperature'
    IF(.NOT.newton_candidate_is_acceptable(physical_iterate_valid))ERROR STOP 'time_init continuation rejected'
    nb_args=2;switch%steady=.TRUE.
    IF(.NOT.newton_candidate_is_acceptable(.FALSE.))ERROR STOP 'diffred continuation rejected'
    switch%steady=.FALSE.;switch%psdtime=.TRUE.
    IF(.NOT.newton_candidate_is_acceptable(.FALSE.))ERROR STOP 'pseudo-time continuation rejected'
    retained=sol%u
    result%status=solver_status_t(solve_retry,0,'Newton iteration limit reached')
    result%iteration_limit_reached=.TRUE.
    CALL handle_newton_result(result)
    IF(ANY(sol%u/=retained))ERROR STOP 'budget output changed raw state'
    IF(result%status%outcome/=solve_retry)ERROR STOP 'budget output relabelled as converged'

    ! A negative neutral on one rank blocks checkpoint acceptance but permits capped output.
    CALL set_uniform_state(state(1.d0,0.d0,2.d0,1.d0))
    IF (MPIvar%glob_id==MPIvar%glob_size-1) sol%u(5)=-.1d0
    retained=sol%u
    physical_iterate_valid=physical_solution_is_admissible(sol%u)
    IF (physical_iterate_valid) ERROR STOP 'negative neutral accepted as a recovery checkpoint'
    switch%psdtime=.FALSE.; nb_args=1
    IF (newton_candidate_is_acceptable(physical_iterate_valid)) ERROR STOP 'time_init accepted neutral undershoot as converged'
    CALL handle_newton_result(result)
    nb_args=2; switch%steady=.TRUE.
    IF (newton_candidate_is_acceptable(physical_iterate_valid)) ERROR STOP 'diffred accepted neutral undershoot as converged'
    CALL handle_newton_result(result)
    IF (ANY(sol%u/=retained) .OR. result%status%outcome/=solve_retry) ERROR STOP 'capped neutral state or outcome changed'
    switch%steady=.FALSE.;switch%ME=.TRUE.;nb_args=1
    IF(newton_candidate_is_acceptable(.FALSE.))ERROR STOP 'moving equilibrium allowed bootstrap exception'
    time%legacy_input=.FALSE.;switch%steady=.TRUE.
    IF(newton_candidate_is_acceptable(.FALSE.))ERROR STOP 'physical timestep allowed bootstrap exception'
    IF(.NOT.newton_candidate_is_acceptable(.TRUE.))ERROR STOP 'admissible physical state rejected'
  END SUBROUTINE check_bootstrap_policy

  SUBROUTINE check_driver_domain_failure()
    TYPE(newton_result_t) :: result
    REAL*8 :: rejected(10)

    time%legacy_input=.TRUE.;switch%steady=.TRUE.;switch%ME=.FALSE.
    adapt%adaptivity=.TRUE.;adapt%div_adapt=.TRUE.
    adapt%max_divergence_refinements=4
    divergence_refinements=0;divergence_checkpoint_available=.FALSE.
    CALL set_uniform_state(state(1.d0,0.d0,1.d0,1.d0))
    IF(MPIvar%glob_id==MPIvar%glob_size-1)CALL set_uniform_state(state(1.d0,0.d0,-1.d0,.2d0))
    sol%u0(:,1)=sol%u
    rejected=sol%u
    physical_iterate_valid=.TRUE.
    CALL solve_nonlinear_system(result)
    IF(result%status%outcome/=solve_retry.OR.result%iterations/=1)ERROR STOP 'Newton domain rejection lost'
    IF(physical_iterate_valid)ERROR STOP 'assembly failure bypassed domain recovery route'
    IF(divergence_refinements/=0)ERROR STOP 'missing checkpoint consumed a refinement'
    IF(ANY(sol%u/=rejected))ERROR STOP 'failed domain recovery changed current state'
    IF(result%iteration_limit_reached)ERROR STOP 'domain failure mislabeled as budget output'
    physical_iterate_valid=.TRUE.
    CALL solve_nonlinear_system(result,predicted=.TRUE.)
    IF(result%status%outcome/=solve_retry)ERROR STOP 'invalid prediction did not request fallback'
    IF(physical_iterate_valid.OR.divergence_refinements/=0)ERROR STOP 'prediction attempted mesh recovery'
  END SUBROUTINE check_driver_domain_failure

  FUNCTION state(density,velocity,ion_internal,electron_internal) RESULT(U)
    REAL*8, INTENT(IN) :: density,velocity,ion_internal,electron_internal
    REAL*8 :: U(5)

    U=[density,density*velocity,density*(ion_internal+.5d0*velocity**2),density*electron_internal,.1d0]
  END FUNCTION state

  SUBROUTINE set_uniform_state(U)
    REAL*8, INTENT(IN) :: U(5)
    sol%u=[U,U]
  END SUBROUTINE set_uniform_state

  SUBROUTINE expect_status(expected,label)
    INTEGER, INTENT(IN) :: expected
    CHARACTER(*), INTENT(IN) :: label
    TYPE(solver_status_t) :: status

    CALL check_temperature_exchange_domain(status)
    IF(status%outcome==expected)RETURN
    WRITE(*,*)label,': rank, expected, actual:',MPIvar%glob_id,expected,status%outcome
    ERROR STOP 'exchange source-domain policy'
  END SUBROUTINE expect_status
END PROGRAM test_exchange_domain

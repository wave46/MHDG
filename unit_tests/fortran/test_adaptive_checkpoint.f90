PROGRAM test_adaptive_checkpoint
  ! Run from lib/ with make check-adaptive-checkpoint; no plasma solve or MPI
  ! initialization is needed to exercise these production checkpoint routines.
  USE Main_utils, ONLY: update_uiter_qiter_best, update_uconv_qconv
  USE Main_utils, ONLY: begin_diffusion_stage, retry_diffusion_stage, newton_refinement_required, &
       accept_newton_update, physical_iterate_valid, ir, errNR, max_osc, restart_adapt, uiter, it, nts, &
       advance_time_step, prepare_time_step, solve_time_step_trial, diffusion_backoff_needed, newton_result_t, setSolName
  USE time_stepping, ONLY: next_physical_time, schedule_half_step, update_timestep_growth, reset_timestep_growth
  USE globals, ONLY: sol, time, switch, phys, adapt, numer, matK, simpar, input, refElPol
  USE MPI_OMP, ONLY: MPIvar
  USE solver_status, ONLY: solve_retry, solve_success
  IMPLICIT NONE
  REAL*8, POINTER :: best_u(:) => NULL(), best_q(:) => NULL()
  REAL*8 :: u(2), q(4), resized_u(3), resized_q(6)

  u = [1.d0,2.d0]
  q = [3.d0,4.d0,5.d0,6.d0]
  CALL update_uiter_qiter_best(best_u,best_q,u,q)
  IF (ANY(best_u /= u) .OR. ANY(best_q /= q)) ERROR STOP 'initial checkpoint'

  ! A better Newton iterate on the SAME mesh must replace the saved values.
  u = [7.d0,8.d0]
  q = [9.d0,10.d0,11.d0,12.d0]
  CALL update_uiter_qiter_best(best_u,best_q,u,q)
  IF (ANY(best_u /= u) .OR. ANY(best_q /= q)) ERROR STOP 'stale same-size checkpoint'
  u = -1.d0
  q = -2.d0
  IF (ANY(best_u /= [7.d0,8.d0]) .OR. ANY(best_q /= [9.d0,10.d0,11.d0,12.d0])) &
    ERROR STOP 'checkpoint must own a copy'

  ! Mesh adaptation changes both buffer sizes. Subsequent same-size updates
  ! must still refresh; the old implementation froze after this allocation.
  resized_u = [13.d0,14.d0,15.d0]
  resized_q = [16.d0,17.d0,18.d0,19.d0,20.d0,21.d0]
  CALL update_uiter_qiter_best(best_u,best_q,resized_u,resized_q)
  IF (SIZE(best_u) /= 3 .OR. SIZE(best_q) /= 6) ERROR STOP 'checkpoint resize'
  resized_u = resized_u+10.d0
  resized_q = resized_q+20.d0
  CALL update_uiter_qiter_best(best_u,best_q,resized_u,resized_q)
  IF (ANY(best_u /= resized_u) .OR. ANY(best_q /= resized_q)) ERROR STOP 'stale remeshed checkpoint'

  ! Convergence saves the actual completed solution, which may differ from
  ! the previously recorded best iterate; neither copy aliases the other.
  ALLOCATE(sol%u(2),sol%q(4),sol%u_conv(3),sol%q_conv(6))
  sol%u = u
  sol%q = q
  CALL update_uconv_qconv(best_u,best_q)
  CALL update_uconv_qconv(sol%u,sol%q)
  IF (SIZE(sol%u_conv) /= 2 .OR. SIZE(sol%q_conv) /= 4) ERROR STOP 'projection checkpoint resize'
  IF (ANY(sol%u_conv /= u) .OR. ANY(sol%q_conv /= q)) ERROR STOP 'completed-state checkpoint'
  IF (ANY(best_u /= resized_u) .OR. ANY(best_q /= resized_q)) ERROR STOP 'best-iterate checkpoint changed'
  sol%u = -3.d0
  sol%q = -4.d0
  IF (ANY(sol%u_conv /= u) .OR. ANY(sol%q_conv /= q)) ERROR STOP 'completed checkpoint aliases solution'
  DEALLOCATE(best_u,best_q,sol%u,sol%q,sol%u_conv,sol%q_conv)
  WRITE(*,*) 'adaptive checkpoint: repeated updates, remeshing, independent copies and completed-state refresh PASS'
  CALL check_diffusion_continuation()
  CALL check_growth_at_nonzero_start()
CONTAINS
  SUBROUTINE check_growth_at_nonzero_start()
    REAL*8, PARAMETER :: time_scale = 1.374d-7
    REAL*8 :: endpoint, proposal
    INTEGER :: step, status
    LOGICAL :: finished, grew
    CHARACTER(160) :: message

    switch%psdtime = .FALSE.
    time%legacy_input = .FALSE.
    time%mode = 'adaptive'
    time%dt_grow_on_easy = .TRUE.
    time%dt_reduce_on_failure = .TRUE.
    time%dt_min = 1.d-6/time_scale
    time%dt_max = 1.d0/time_scale
    time%dt_growth_factor = 1.2d0
    time%dt_growth_easy_steps = 2
    time%t = 33.9d0/time_scale
    time%t_final = 57.9d0/time_scale
    proposal = 1.d-3/time_scale
    time%dt_next = proposal
    CALL reset_timestep_growth()
    DO step = 1,3
       CALL next_physical_time(endpoint,finished,status,message)
       IF (finished .OR. status /= 0) ERROR STOP 'could not select full physical step'
       time%dt = endpoint-time%t
       time%t = endpoint
       CALL update_timestep_growth(12,1.d0/step,.TRUE.,grew)
       IF (grew .NEQV. (step == 3)) ERROR STOP 'physical step growth at nonzero start'
    END DO
    IF (time%dt_next /= proposal*time%dt_growth_factor) ERROR STOP 'wrong physical step growth factor'

    time%t_final = time%t+0.5d0*time%dt_next
    CALL next_physical_time(endpoint,finished,status,message)
    IF (finished .OR. status /= 0 .OR. endpoint /= time%t_final) ERROR STOP 'could not select clipped final step'
    time%dt = endpoint-time%t
    time%t = endpoint
    CALL update_timestep_growth(10,0.1d0,.TRUE.,grew)
    IF (grew .OR. time%growth%nr_iterations /= 0) ERROR STOP 'clipped final step retained growth history'
    WRITE(*,*) 'adaptive checkpoint: physical step growth at nonzero start and clipped final step PASS'
  END SUBROUTINE check_growth_at_nonzero_start

  SUBROUTINE check_diffusion_continuation()
    TYPE(newton_result_t) :: result
    CHARACTER(160) :: message
    CHARACTER(1024) :: mesh_name, output_name
    INTEGER :: status, step
    REAL*8 :: base, failed_endpoint
    LOGICAL :: grew, finished

    time%mode = 'adaptive'
    time%legacy_input = .TRUE.
    switch%psdtime = .TRUE.
    switch%steady = .FALSE.
    switch%ME = .FALSE.
    switch%external_heating = .FALSE.
    time%dt_reduce_on_failure = .TRUE.
    time%dt_grow_on_easy = .TRUE.
    time%dt = 1.d0
    time%dt_min = 0.3d0
    time%dt_max = 2.d0
    time%dt_growth_factor = 1.5d0
    time%dt_growth_easy_steps = 1
    time%dt_next = time%dt
    time%t = 10.d0
    time%it = 0
    time%ik = 4
    switch%diffred = 0.8d0
    switch%diffred_min_decrement = 0.07d0
    simpar%refval_time = 1.d0
    simpar%refval_diffusion = 1.d0
    MPIvar%glob_id = 0
    IF (retry_diffusion_stage(message)) ERROR STOP 'backoff without a converged diffusion'
    adapt%adaptivity = .TRUE.
    adapt%div_adapt = .TRUE.
    numer%nrp = 10
    numer%tNR = 2.d-4
    numer%div = 1.d5
    numer%newton_convergence = 'update'
    adapt%osc_adapt = .FALSE.
    ir = numer%nrp
    errNR = 3.d-4
    physical_iterate_valid = .TRUE.
    IF (newton_refinement_required(errNR,.TRUE.,ir)) ERROR STOP 'iteration cap triggered divergence refinement'
    IF (.NOT.accept_newton_update(result)) ERROR STOP 'admissible capped pseudo-step rejected'
    IF (.NOT.result%iteration_limit_reached .OR. result%status%outcome/=solve_success) ERROR STOP 'capped step outcome'
    result = newton_result_t()
    ir = ir-1
    IF (accept_newton_update(result)) ERROR STOP 'accepted before the iteration cap'
    ir = numer%nrp
    physical_iterate_valid = .FALSE.
    IF (accept_newton_update(result)) ERROR STOP 'accepted inadmissible capped iterate'
    IF (.NOT.newton_refinement_required(errNR,.FALSE.,ir)) ERROR STOP 'inadmissible iterate bypassed refinement'
    physical_iterate_valid = .TRUE.
    errNR = 2.d0*numer%div
    IF (accept_newton_update(result)) ERROR STOP 'accepted divergent capped iterate'
    IF (.NOT.newton_refinement_required(errNR,.TRUE.,ir)) ERROR STOP 'divergent iterate bypassed refinement'
    errNR = 3.d-4
    adapt%osc_adapt = .TRUE.
    adapt%osc_tol = -2.d0
    max_osc = -1.d0
    IF (accept_newton_update(result)) ERROR STOP 'cap bypassed oscillation recovery'
    adapt%osc_adapt = .FALSE.
    adapt%adaptivity = .FALSE.
    CALL schedule_half_step(11.d0,status,message)
    IF (status /= 0 .OR. time%dt_next /= 0.5d0) ERROR STOP 'timestep halving'
    ! The same adaptive schedule in physical time retains its existing floor rule.
    switch%psdtime = .FALSE.
    time%legacy_input = .FALSE.
    IF (accept_newton_update(result)) ERROR STOP 'physical step accepted an unconverged iterate'
    CALL schedule_half_step(10.5d0,status,message)
    IF (status == 0 .OR. time%dt_next /= 0.5d0) ERROR STOP 'physical step entered diffusion recovery'
    time%dt_next = 1.5d0
    CALL schedule_half_step(11.5d0,status,message)
    IF (status /= 0 .OR. time%dt_next /= 0.75d0) ERROR STOP 'physical retry must halve the failed interval'
    switch%psdtime = .TRUE.
    time%legacy_input = .TRUE.
    time%dt_next = 0.5d0
    CALL schedule_half_step(10.5d0,status,message)
    IF (status /= 0 .OR. time%dt_next /= time%dt_min) ERROR STOP 'skipped exact dt_min'
    CALL schedule_half_step(10.3d0,status,message)
    IF (status == 0) ERROR STOP 'step below dt_min'
    time%dt_next = time%dt
    CALL update_timestep_growth(4,1.d0,.TRUE.,grew)
    CALL update_timestep_growth(3,0.5d0,.TRUE.,grew)
    IF (.NOT.grew .OR. time%dt_next /= 1.5d0) ERROR STOP 'timestep growth'

    ALLOCATE(sol%u(1),sol%q(1),sol%u_tilde(1),sol%u0(1,1),uiter(1))
    ALLOCATE(sol%u_conv(1),sol%q_conv(1))
    sol%u = 1.d0
    sol%q = 2.d0
    sol%u_tilde = 3.d0
    sol%u0 = 1.d0
    sol%Nt = 4
    it = 5
    nts = 10
    ALLOCATE(sol%time(nts),sol%tres(nts))
    sol%tres = 1.d0
    restart_adapt = .FALSE.
    matK%start = .TRUE.
    mesh_name = 'unit_mesh_P1'
    input%save_folder = ''
    refElPol%nDeg = 1
#ifdef KEQUATION
    phys%diff_k_min = 0.d0
#endif
#ifdef TEMPERATURE
    phys%diff_pari = 0.d0
    phys%diff_pare = 0.d0
#endif
    phys%diff_n = 5.d0
    CALL setSolName(output_name,mesh_name,0,.TRUE.,.TRUE.)
    IF (INDEX(output_name,'_DPe0.500E+01') == 0) ERROR STOP 'adaptive diffusion filename format'

    switch%diffred = 0.5d0
    phys%diff_u = 10.d0
    time%t = 1000.d0
    time%dt_next = 0.9d0
    CALL begin_diffusion_stage()
    IF (phys%diff_n/=2.5d0) ERROR STOP 'initial target'

    ! Model accepted steps at D=2.5 and force a failure after growth from 0.9 to 1.8 s.
    CALL prepare_time_step(finished)
    sol%u = -1.d0
    sol%q = -2.d0
    sol%u_tilde = -3.d0
    sol%u0 = -1.d0
    sol%Nt = 5
    time%ik = 5
    time%it = 1
    time%t = 1000.9d0
    time%dt_growth_factor = 2.d0
    CALL update_timestep_growth(4,1.d0,.TRUE.,grew)
    CALL update_timestep_growth(3,0.5d0,.TRUE.,grew)
    IF (.NOT.grew .OR. time%dt_next/=1.8d0) ERROR STOP 'expected growth before diffusion failure'
    numer%nrp = 0
    CALL solve_time_step_trial(result,finished,failed_endpoint)
    IF (finished .OR. result%status%outcome/=solve_retry) ERROR STOP 'expected rejected pseudo-step'
    CALL schedule_half_step(failed_endpoint,status,message)
    IF (status/=0 .OR. time%dt_next/=0.45d0 .OR. phys%diff_n/=2.5d0) ERROR STOP 'wrong retry at same diffusion'
    IF (ANY(sol%u/=1.d0) .OR. ANY(sol%q/=2.d0) .OR. ANY(sol%u0/=1.d0) .OR. &
        ANY(sol%u_tilde/=3.d0)) ERROR STOP 'stage rollback lost plasma'
    IF (sol%Nt/=4 .OR. time%ik/=4 .OR. time%it/=0 .OR. time%t/=1000.d0) ERROR STOP 'stage rollback lost clock'

    CALL prepare_time_step(finished)
    IF (time%t_target/=1000.45d0) ERROR STOP 'retry used wrong starting time or step'
    time%it = 1
    time%t = time%t_target
    time%dt_next = 1.8d0
    CALL solve_time_step_trial(result,finished,failed_endpoint)
    CALL schedule_half_step(failed_endpoint,status,message)
    IF (status/=0 .OR. time%dt_next/=time%dt_min) ERROR STOP 'repeated failure skipped timestep floor'

    ! Starting at the floor exhausts this target even if the step grows before failure.
    CALL prepare_time_step(finished)
    sol%u = -1.d0
    sol%Nt = 5
    time%it = 1
    time%ik = 5
    time%t = 1000.d0+time%dt_min
    time%dt_next = 1.8d0
    CALL solve_time_step_trial(result,finished,failed_endpoint)
    CALL schedule_half_step(failed_endpoint,status,message)
    IF (status==0) ERROR STOP 'halved below the timestep floor'
    IF (.NOT.retry_diffusion_stage(message)) ERROR STOP 'expected smaller cut'
    IF (phys%diff_n/=3.75d0 .OR. phys%diff_u/=7.5d0 .OR. time%dt_next/=0.9d0) ERROR STOP 'wrong backoff base'
    IF (ANY(sol%u/=1.d0) .OR. sol%Nt/=4 .OR. time%t/=1000.d0) ERROR STOP 'backoff lost stage checkpoint'

    CALL solve_time_step_trial(result,finished,failed_endpoint)
    CALL schedule_half_step(failed_endpoint,status,message)
    IF (status/=0 .OR. time%dt_next/=0.45d0) ERROR STOP 'new target inherited the exhausted timestep floor'

    DO step = 1,10
       base = phys%diff_n
       CALL begin_diffusion_stage()
       IF (ABS(phys%diff_n/base-(1.d0-MIN(0.5d0,0.25d0*1.25d0**(step/2))))>1.d-13) &
            ERROR STOP 'diffusion decrement growth'
    ENDDO
    ! No Newton update exists to accept when the trial budget is empty.
    CALL advance_time_step(result,finished)
    IF (finished .OR. result%status%outcome/=solve_retry .OR. &
        INDEX(result%status%message,'Minimum diffusion decrement failed')==0) ERROR STOP 'diffred exhaustion'
    IF (ABS(phys%diff_n/base-0.93d0)>1.d-13 .OR. time%dt_next/=time%dt_min) &
         ERROR STOP 'minimum decrement or minimum timestep skipped'
    IF (time%t/=1000.d0 .OR. sol%Nt/=4 .OR. ANY(sol%u_tilde/=3.d0)) ERROR STOP 'retries advanced accepted state'
    WRITE(*,*) 'adaptive diffred: timestep floor, stage rollback, growth and exhaustion PASS'
    CALL check_replay_progress()
  END SUBROUTINE check_diffusion_continuation

  SUBROUTINE check_replay_progress()
    REAL*8 :: base
    CHARACTER(160) :: message

    ! The preceding test finished at the minimum cut of 0.07. Allow smaller
    ! cuts for this fixture and start a fresh stage from the current state.
    switch%diffred_min_decrement = 0.02d0
    time%dt_min = 1.d-5
    time%dt_next = 0.01953125d0
    base = phys%diff_n
    CALL begin_diffusion_stage()
    CALL reject_replay(0.058594d0,[2.82d-5],.FALSE.)
    CALL reject_replay(0.074219d0,[2.50d-5,3.00d-5],.FALSE.)
    CALL reject_replay(0.066641d0,[2.61d-5],.FALSE.)
    CALL reject_replay(0.069095d0,[2.56d-5],.TRUE.)
    IF (.NOT.retry_diffusion_stage(message)) ERROR STOP 'stalled target did not back off'
    IF (ABS(phys%diff_n/base-0.965d0)>1.d-13 .OR. time%dt_next/=0.01953125d0) ERROR STOP 'wrong stall backoff'

    ! New target, worse absolute residual. Two small time gains can accumulate;
    ! later a residual gain alone buys another replay.
    CALL reject_replay(0.01d0,[1.d-3],.FALSE.)
    CALL reject_replay(0.0103d0,[1.d-3],.FALSE.)
    CALL reject_replay(0.0106d0,[1.d-3],.FALSE.)
    CALL reject_replay(0.0106d0,[1.d-3],.FALSE.)
    CALL reject_replay(0.01d0,[8.d-4,1.d-3],.FALSE.)
    CALL reject_replay(0.01d0,[8.d-4],.FALSE.)
    CALL reject_replay(0.01d0,[8.d-4],.TRUE.)
    IF (.NOT.retry_diffusion_stage(message)) ERROR STOP 'second stall backoff'

    ! The minimum diffusion cut still gets timestep recovery down to dt_min.
    CALL reject_replay(0.01d0,[1.d-3],.FALSE.)
    CALL reject_replay(0.01d0,[1.d-3],.FALSE.)
    CALL reject_replay(0.01d0,[1.d-3],.FALSE.)
    WRITE(*,*) 'adaptive diffred: stalled replays, residual progress, per-target reset and minimum cut PASS'
  END SUBROUTINE check_replay_progress

  SUBROUTINE reject_replay(advance, residuals, expect_backoff)
    REAL*8, INTENT(IN) :: advance, residuals(:)
    LOGICAL, INTENT(IN) :: expect_backoff
    TYPE(newton_result_t) :: result
    REAL*8 :: endpoint
    INTEGER :: status
    LOGICAL :: finished
    CHARACTER(160) :: message

    CALL prepare_time_step(finished)
    sol%tres(sol%Nt+1:sol%Nt+SIZE(residuals)) = residuals
    sol%Nt = sol%Nt+SIZE(residuals)
    time%it = SIZE(residuals)
    time%ik = time%ik+time%it
    time%t = time%t+advance
    CALL solve_time_step_trial(result,finished,endpoint)
    IF (finished .OR. result%status%outcome/=solve_retry) ERROR STOP 'expected failed replay'
    IF (time%dt_next<=time%dt_min) ERROR STOP 'stall fixture reached timestep floor'
    IF (diffusion_backoff_needed() .NEQV. expect_backoff) ERROR STOP 'wrong diffusion progress decision'
    IF (.NOT.expect_backoff) THEN
       CALL schedule_half_step(endpoint,status,message)
       IF (status/=0) ERROR STOP 'could not halve replay timestep'
    ENDIF
  END SUBROUTINE reject_replay
END PROGRAM test_adaptive_checkpoint

PROGRAM test_neutral_wall_input
  USE input_reader, ONLY: read_input
  USE hdg_residual_module, ONLY: hdg_residual
  USE globals, ONLY: phys, numer, input, switch, adapt, lssolver, simpar, time
  USE MPI_OMP, ONLY: MPIvar
  IMPLICIT NONE
  CHARACTER(LEN=16) :: argument
  REAL*8 :: ohmic_coeff, eta_1ev
  INTEGER :: ierr

  CALL get_command_argument(1, argument)
  IF (argument == '--build-kind') THEN
#ifdef KEQUATION
     WRITE (*,'(A)') 'k'
#else
     WRITE (*,'(A)') 'non-k'
#endif
     STOP
  ENDIF

  MPIvar%glob_id = 0
  MPIvar%glob_size = 1
  CALL read_input()
  IF (argument == '--feedback') THEN
     IF (adapt%adaptivity .OR. .NOT. adapt%repair_initial_mesh) ERROR STOP 'independent startup repair'
     WRITE (*,'(A,3(1X,ES24.16))') 'FEEDBACK_GAINS', phys%feedback_propotional_gain, &
          phys%feedback_integral_gain, phys%feedback_derivative_gain
     STOP
  ENDIF
  IF (argument == '--defaults') THEN
     ohmic_coeff = phys%Pohmic
     eta_1ev = ohmic_coeff*simpar%refval_temperature**1.5d0 * &
          simpar%refval_mass*simpar%refval_specenergydens/simpar%refval_time
     IF (.NOT. (ABS(eta_1ev/7.89722265d-4 - 1.d0) < 1.d-6)) ERROR STOP 'Ohmic resistivity at 1 eV'
     IF (numer%newton_positivity_backtracking .OR. adapt%repair_initial_mesh) ERROR STOP 'explicit opt-out lost'
     IF (switch%neutral_perpendicular_diffusion .OR. switch%testcase /= 52) ERROR STOP 'switch override lost'
     IF (input%transport_model_path /= 'other.nml' .OR. SIZE(adapt%param_est) /= 2) ERROR STOP 'input override lost'
     IF (phys%epn /= 0.d0 .OR. switch%diffred /= 0.75d0) ERROR STOP 'explicit exponents or multiplier lost'
     IF (ABS(phys%diff_nn_min*simpar%refval_diffusion - 200.d0) > 1.d-12) ERROR STOP 'inherited neutral floor'
     IF (ABS(phys%diff_nn*simpar%refval_diffusion - 300.d0) > 1.d-12) ERROR STOP 'explicit neutral maximum'
     IF (switch%psdtime .OR. .NOT. time%legacy_input .OR. time%units /= 'normalized' .OR. &
          time%dt0 /= 100.d0 .OR. time%nts /= 10) ERROR STOP 'explicit legacy step'
     IF (phys%bcflags(2) /= 1 .OR. SIZE(adapt%n_quant_ind) /= 1) ERROR STOP 'partial override'
     CALL chdir('defaults', ierr)
     IF (ierr /= 0) ERROR STOP 'missing defaults fixture'
     CALL read_input()
     IF (phys%Pohmic /= ohmic_coeff) ERROR STOP 'Ohmic coefficient depends on legacy input'
     IF (.NOT. switch%neutral_perpendicular_diffusion .OR. switch%testcase /= 54) ERROR STOP 'switch defaults'
     IF (switch%RMP .OR. switch%Ripple .OR. .NOT. input%field_direction_from_element_flux) ERROR STOP 'field defaults'
     IF (input%transport_model_path /= 'transport_model.nml' .OR. &
          input%impurity_model_path /= 'impurity_model.nml') ERROR STOP 'stale model paths'
     IF (.NOT. adapt%adaptivity .OR. .NOT. adapt%align_mesh .OR. adapt%evaluator /= 3 .OR. &
          adapt%max_elements /= 30000 .OR. SIZE(adapt%n_quant_ind) /= 4) ERROR STOP 'adaptivity defaults'
     IF (ANY(adapt%n_quant_ind /= [1,7,8,11])) ERROR STOP 'indicator fields'
     IF (SIZE(adapt%param_est) /= 4) ERROR STOP 'estimator field count'
     IF (ANY(adapt%param_est /= [1,7,8,11])) ERROR STOP 'estimator fields'
     IF (ANY(phys%bcflags /= [1,50,1,1,55,56,50,2,50,50])) ERROR STOP 'boundary defaults'
     IF (.NOT. switch%psdtime .OR. time%mode /= 'adaptive' .OR. time%units /= 'seconds' .OR. &
          time%nts /= 5 .OR. ABS(time%dt0*simpar%refval_time-1.d-4) > 1.d-16 .OR. &
          ABS(time%dt_min*simpar%refval_time-1.d-6) > 1.d-18) ERROR STOP 'startup clock'
     IF (numer%stab /= 2 .OR. .NOT. numer%newton_positivity_backtracking .OR. &
          numer%newton_backtrack_min /= 0.01d0) ERROR STOP 'Newton defaults'
     IF (.NOT. switch%flux_limiter .OR. phys%neutral_flux_limiter_mode /= 'lagged_flux_limiter' .OR. &
          phys%neutral_flux_limiter_tn_source /= 'ti' .OR. &
          ABS(phys%neutral_flux_limiter_tn*simpar%refval_temperature-5.d0)>1.d-12) ERROR STOP 'limiter defaults'
     IF (lssolver%rprecond /= 1 .OR. numer%npartor /= 1) ERROR STOP 'solver defaults'
#ifdef WITH_PASTIX
     IF (lssolver%sollib /= 1) ERROR STOP 'expected PaStiX'
#elif defined(WITH_PETSC)
     IF (lssolver%sollib /= 3) ERROR STOP 'expected PETSc'
#elif defined(WITH_PSBLAS)
     IF (lssolver%sollib /= 2) ERROR STOP 'expected PSBLAS'
#endif
     IF (ABS(phys%diff_nn_min*simpar%refval_diffusion - 1.d0) > 1.d-12) ERROR STOP 'default neutral floor'
     IF (ABS(phys%diff_nn*simpar%refval_diffusion/2.d8 - 1.d0) > 1.d-12) ERROR STOP 'default neutral maximum'
     IF (phys%epn /= 2.5d0) ERROR STOP 'parallel conductivity exponent'
     IF (ANY(ABS([phys%T_fluxlim_maxi,phys%T_fluxlim_maxe]*simpar%refval_temperature - 150.d3) > 1.d-9)) &
          ERROR STOP 'conductivity ceilings in eV'
     IF (ANY(ABS([phys%diff_n,phys%diff_u,phys%diff_e,phys%diff_ee,phys%diff_vort]* &
          simpar%refval_diffusion - 20.d0) > 1.d-12)) ERROR STOP 'startup diffusion'
     IF (switch%diffred /= 0.5d0) ERROR STOP 'adaptive diffusion multiplier'
     WRITE (*,'(A)') 'NAMELIST DEFAULTS PASS'
     STOP
  ENDIF
  WRITE (*,'(A,1X,I0)') 'TESTCASE', switch%testcase
  WRITE (*,'(A,1X,L1)') 'FIELD_DIRECTION_FROM_ELEMENT_FLUX', input%field_direction_from_element_flux
  WRITE (*,'(A,2(1X,ES24.16))') 'NEUTRAL_WALL_ALBEDOS', &
       phys%Re_n, phys%Re_n_pump
  WRITE (*,'(A,1X,L1)') 'RECYCLE_PLASMA_DIFFUSION', phys%recycle_plasma_diffusion
  WRITE (*,'(A,1X,I0)') 'STABILIZATION_TYPE', numer%stab
  WRITE (*,'(A,5(1X,ES24.16))') 'STABILIZATION_TAU', numer%tau(1:5)
  WRITE (*,'(A,1X,L1)') 'BOHM_MOMENTUM_ALWAYS_INCLUDE_DIFFUSION', phys%bohm_momentum_always_include_diffusion
  WRITE (*,'(A,1X,A)') 'CORE_HEAT_MODE',TRIM(phys%core_heat_conduction_mode)
  WRITE (*,'(A,1X,A)') 'NEWTON_FORMULATION',TRIM(numer%newton_formulation)
  WRITE (*,'(A,1X,A)') 'NEWTON_CONVERGENCE',TRIM(numer%newton_convergence)
  WRITE (*,'(A,1X,A)') 'RESIDUAL_REPORT_MODE',TRIM(hdg_residual%get_mode())
END PROGRAM test_neutral_wall_input

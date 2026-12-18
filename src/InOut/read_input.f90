!**********************************
! project: MHDG
! file: READ_input.f90
! date: 04/09/2016
! Subroutine for input file loading
!**********************************

!********************************
! Loads input file
!********************************
MODULE input_reader
  IMPLICIT NONE
  PRIVATE
  PUBLIC :: read_input, read_transport_model_input, read_impurity_radiation_input

CONTAINS

SUBROUTINE READ_input()
  USE, INTRINSIC :: ieee_arithmetic, ONLY: ieee_is_finite
  USE adimensionalization_module, ONLY: adimensionalization
  USE prec_const
  USE globals
  USE MPI_OMP
  USE hdg_residual_module, ONLY: hdg_residual
  USE density_diagnostics_module, ONLY: reset_density_diagnostics
  USE neutral_flux_limiter, ONLY: neutral_tn_source_invalid, &
       neutral_tn_source_ti, neutral_tn_source_fixed, parse_neutral_tn_source
  USE balance_diagnostics, ONLY: balance_mode_invalid, &
       parse_balance_diagnostics_mode, balance_diagnostics_mode_name, &
       balance_diag, balance_mode_off
  IMPLICIT NONE

  LOGICAL               :: dd_metis
  LOGICAL               :: driftdia,driftexb, axisym, steady,dotiming,psdtime,bxgradb, read_gmsh,readMeshFromSol, set_2d_order, gmsh2h5,igz, adaptivity, time_adapt, NR_adapt, div_adapt, rest_adapt,osc_adapt
  LOGICAL               :: ckeramp,saveNR,filter,saveTau,transport_1d,lstiming,fixdPotLim,dirivortcore,dirivortlim,convvort,logrho
  LOGICAL               :: check_neutral_positivity, saveNR_debug
  LOGICAL               :: valid_wall_recycling, retired_source
  INTEGER               :: thresh, difcor, tis, stab,pertini,init,order_2d
  INTEGER               :: itmax, itrace, rest, istop, sollib, kspitrace,rprecond, Nrprecond, kspitmax, kspnorm, gmresres,mglevels,mgtypeform,mgcycletype
  INTEGER               :: uinput, printint, testcase, nrp, i
  INTEGER               :: neutral_flux_limiter_tn_source_id
  INTEGER               :: balance_diagnostics_mode_id
  INTEGER               :: nts, tsw, freqdisp, freqsave, shockcp, limrho
  INTEGER               :: shockcp_adapt, evaluator, difference, freq_t_adapt,freq_NR_adapt, quant_ind
  INTEGER               :: max_divergence_refinements, max_oscillation_refinements, max_elements, max_boundary_repairs
  INTEGER,ALLOCATABLE,DIMENSION(:) :: n_quant_ind,param_est
  INTEGER               :: num_param_est, num_n_quant_ind
  REAL*8                :: thr_ind, tol_est, osc_tol, osc_check
  REAL*8                :: alignment_max_stretch, gradient_spacing_ratio, mesh_size_min, mesh_size_max
  INTEGER, ALLOCATABLE  :: gradient_fields(:)
  LOGICAL               :: align_mesh, velocity_local_sound, limit_transfer, repair_initial_mesh
  LOGICAL               :: newton_positivity_backtracking
  REAL*8                :: newton_backtrack_min
  REAL*8                :: projection_recovery_distance_ratio
  INTEGER               :: bcflags(1:10), ntor, ptor, npartor,bohmtypebc
  REAL*8                :: dt0, R0, diff_n, diff_u, tau(1:7), tNr, tTM, div, Tbg, neutralp_lambda
  REAL*8                :: tfi, a, bohmth,bohm_density_thresh,bohm_energy_thresh, q, diffred, diffred_min_decrement, diffmin
  REAL*8, PARAMETER     :: time_input_unset = -HUGE(1.d0)
  REAL*8                :: t_start, t_final
  LOGICAL               :: adaptive_continuation
  CHARACTER(LEN=16)     :: time_mode, time_units
  LOGICAL               :: dt_reduce_on_failure, dt_grow_on_easy, newton_predictor
  REAL*8                :: newton_predictor_rate_limit
  REAL*8                :: dt_min, dt_max, dt_growth_factor
  INTEGER               :: dt_growth_easy_steps
  REAL*8                :: sc_coe, so_coe, df_coe, thr, thrpre, minrho, dc_coe, sc_sen
  REAL*8                :: epn, Mref, diff_pari, diff_e, Gmbohm, Gmbohme
  REAL*8                :: ionization_ion_energy_fraction
  REAL*8                :: diff_pare, diff_ee, tie, dumpnr_min,dumpnr_max,dumpnr_width,dumpnr_n0, tmax, tol, rtol, atol
  REAL*8                :: diff_vort, diff_pot, etapar, Potfloat,diagsource(10)
  CHARACTER(100)        :: msg
  CHARACTER(20)         :: kmethd, ptype, kspmethd, pctype
  CHARACTER(80)         :: petsc_factor_solver
  LOGICAL               :: coo_assembly

  CHARACTER(len=20)     :: smther, smther2, prol, restr, solve, restr2, prol2, solve2, mlcycle
  CHARACTER(len=20)     :: aggr_prol, par_aggr_alg, aggr_ord, aggr_filter, csolve, csbsolve, cmat
  INTEGER               :: jsweeps, novr, fill, jsweeps2, novr2, fill2, outer_sweeps, maxlevs, csize, cfill, cjswp
  REAL*8                :: thrsol, thrsol2, mncrratio, athres, cthres
  REAL*8                :: heating_power, heating_dr,heating_dz,heating_sigmar,heating_sigmaz
  REAL*8, PARAMETER     :: heating_ion_fraction_unset = -HUGE(1.d0)
  REAL*8                :: heating_ion_fraction
  INTEGER               :: heating_equation
  REAL*8                :: exbdump, part_source,ener_source, density_source, ener_source_e, ener_source_ee, sigma_source, fluxg_trunc

  ! Info for input and output
  CHARACTER(len = 1000) :: field_path, jtor_path,save_folder, geometry_path,puff_path, target_density_path,target_density_xpr_path, zeff_path
  CHARACTER(len = 1000) :: transport_model_path, impurity_model_path
  INTEGER               :: field_dimensions(3), jtor_dimensions(1:2),puff_dimension, target_density_dimension,target_density_xpr_dimension, zeff_dimension
  LOGICAL               :: field_from_grid, compute_from_flux, field_direction_from_element_flux, divide_by_2pi

  LOGICAL               :: supports_element_flux_direction

  ! RMP and Ripple
  LOGICAL               :: RMP, Ripple
  REAL*8                :: amp_rmp, torElongCoils_rmp, amp_ripple, triang, ellip
  INTEGER               :: nbCoils_rmp, parite, nbRow, nbCoils_ripple

  ! Neutral and Ohmic heating
  REAL*8, PARAMETER     :: legacy_pohmic_unset = -HUGE(1.d0)
  LOGICAL               :: OhmicSrc, apply_trim, recycle_plasma_diffusion, bohm_momentum_always_include_diffusion
  REAL*8                :: Zeff,Pohmic,diff_nn,diff_nn_min,neutralp_ti_supp_eV,Re,Re_pump,puff,feedback_propotional_gain,feedback_integral_gain,feedback_derivative_gain,cryopump_power,puff_slope
  CHARACTER(LEN=40)     :: neutral_flux_limiter_mode
  CHARACTER(LEN=16)     :: neutral_flux_limiter_tn_source
  CHARACTER(LEN=16)     :: newton_convergence,newton_formulation
  REAL*8                :: residual_atol,residual_rtol,residual_scales(7)
  CHARACTER(LEN=16)     :: balance_diagnostics_mode,residual_diagnostics_mode
  LOGICAL               :: line_integrated_density_diagnostics
  REAL*8                :: density_chord(4)
  REAL*8, PARAMETER     :: density_chord_unset = -HUGE(1.d0)
  REAL*8                :: neutral_flux_limiter_tn_eV,neutral_flux_limiter_eps
  REAL*8                :: neutral_flux_limiter_fs_fraction,neutral_flux_limiter_fs_flux_min
  REAL*8, PARAMETER     :: neutral_diffusion_unset = -HUGE(1.d0)
  REAL*8                :: Re_n, Re_n_pump
  REAL*8                :: feedback_propotional_gain_xpr, feedback_integral_gain_xpr, feedback_derivative_gain_xpr
#ifdef KEQUATION
  ! k equation
  REAL*8                :: diff_k_min, diff_k_max, k_max
#endif
  ! Movin Equilibrium
  LOGICAL               :: ME
  LOGICAL               :: diff_reverse_Ip
  REAL*8                :: I_0


  ! impurity radiation
  LOGICAL               :: impurity_radiation

  ! target density
  INTEGER               :: target_variable
  !external heating
  LOGICAL               :: external_heating, external_heating_from_grid
  CHARACTER(1000)       :: external_heating_path

  ! flux limiter
  LOGICAL               :: flux_limiter
  REAL*8                :: c_fli, c_fle
  REAL*8                :: T_fluxlim_maxi, T_fluxlim_maxe
  CHARACTER(LEN=32)     :: core_heat_conduction_mode

  ! 1D diffusion
  LOGICAL               :: import_diffusion_1D, neutral_perpendicular_diffusion, neutral_wall_sources_in_elements
  LOGICAL               :: neutral_flux_limiter_save_diagnostics, neutral_flux_limiter_save_2d
  CHARACTER(1000)       :: diffusion_1D_path

  ! Defining the variables to READ from the file
  NAMELIST /SWITCH_LST/ steady,read_gmsh, readMeshFromSol, set_2d_order, order_2d, gmsh2h5, axisym,external_heating, impurity_radiation, init, driftdia, driftexb, testcase, OhmicSrc, ME,diff_reverse_Ip, target_variable, RMP, Ripple, psdtime, diffred, diffred_min_decrement, diffmin, &
       & shockcp, limrho, difcor, thresh, filter, ckeramp, saveNR, saveTau, transport_1d, fixdPotLim, dirivortcore,dirivortlim, convvort,pertini,&
       & logrho,bxgradb,flux_limiter,import_diffusion_1D,neutral_perpendicular_diffusion,&
       & neutral_wall_sources_in_elements,neutral_flux_limiter_save_diagnostics,neutral_flux_limiter_save_2d,saveNR_debug,dd_metis
  NAMELIST /INPUT_LST/ field_path, field_dimensions,field_from_grid,compute_from_flux,field_direction_from_element_flux,divide_by_2pi, jtor_path, jtor_dimensions,external_heating_path,external_heating_from_grid, save_folder,puff_path,puff_dimension,target_density_path,target_density_dimension,target_density_xpr_path,target_density_xpr_dimension,zeff_path,zeff_dimension, diffusion_1D_path, transport_model_path, impurity_model_path, density_chord
  NAMELIST /NUMER_LST/ tau,nrp,tNR,tTM,div,sc_coe,sc_sen,minrho,so_coe,df_coe,dc_coe,thr,thrpre,stab,dumpnr_min,dumpnr_max,dumpnr_width,dumpnr_n0,ntor,ptor,tmax,npartor,bohmtypebc,exbdump,neutralp_lambda, &
       newton_convergence,newton_formulation,residual_atol,residual_rtol,residual_scales,newton_positivity_backtracking,newton_backtrack_min,check_neutral_positivity
  NAMELIST /ADAPT_LST/ adaptivity,shockcp_adapt, evaluator, param_est, thr_ind, quant_ind, n_quant_ind,tol_est, difference, time_adapt, NR_adapt, freq_t_adapt, freq_NR_adapt, div_adapt, max_divergence_refinements, rest_adapt, osc_adapt, max_oscillation_refinements, osc_tol, osc_check, geometry_path, max_elements, &
       projection_recovery_distance_ratio, align_mesh, alignment_max_stretch, velocity_local_sound, limit_transfer, repair_initial_mesh, &
       gradient_spacing_ratio, gradient_fields, mesh_size_min, mesh_size_max, max_boundary_repairs
  NAMELIST /GEOM_LST/ R0, q
  NAMELIST /MAGN_LST/ amp_rmp,nbCoils_rmp,torElongCoils_rmp,parite,nbRow,amp_ripple,nbCoils_ripple,triang,ellip ! RMP and Ripple
  NAMELIST /TIME_LST/ dt0, nts, tfi, tsw, tis, time_mode, time_units, t_start, t_final, &
       dt_reduce_on_failure, dt_grow_on_easy, dt_min, dt_max, dt_growth_factor, &
       dt_growth_easy_steps, newton_predictor, newton_predictor_rate_limit
#ifndef KEQUATION
  NAMELIST /PHYS_LST/ diff_n, diff_u, diff_e, diff_ee, diff_vort, diff_nn,diff_nn_min,neutralp_ti_supp_eV,I_0, heating_power, heating_dr,heating_dz,heating_sigmar,heating_sigmaz,heating_equation,&
  & Re, Re_pump, Re_n, Re_n_pump, apply_trim, recycle_plasma_diffusion, bohm_momentum_always_include_diffusion, puff,feedback_propotional_gain,feedback_integral_gain,feedback_derivative_gain,&
  & feedback_propotional_gain_xpr, feedback_integral_gain_xpr, feedback_derivative_gain_xpr, cryopump_power,puff_slope, density_source, ener_source_e, ener_source_ee, sigma_source, fluxg_trunc, part_source,ener_source,Zeff, Pohmic, Tbg, bcflags, bohmth,&
    &bohm_density_thresh,bohm_energy_thresh,Gmbohm, Gmbohme, a, Mref, tie, diff_pari, diff_pare, diff_pot, epn, etapar, Potfloat,diagsource, c_fli, c_fle, T_fluxlim_maxi, T_fluxlim_maxe,&
    &core_heat_conduction_mode,&
    &neutral_flux_limiter_mode,neutral_flux_limiter_tn_source,neutral_flux_limiter_tn_eV,&
    &neutral_flux_limiter_eps,neutral_flux_limiter_fs_fraction,neutral_flux_limiter_fs_flux_min,&
    &ionization_ion_energy_fraction, heating_ion_fraction
#else
  NAMELIST /PHYS_LST/ diff_n, diff_u, diff_e, diff_ee, diff_vort, diff_nn,diff_nn_min,neutralp_ti_supp_eV,I_0,heating_power, heating_dr,heating_dz,heating_sigmar,heating_sigmaz,heating_equation, Re, Re_pump, Re_n, Re_n_pump, apply_trim, recycle_plasma_diffusion, bohm_momentum_always_include_diffusion, puff,feedback_propotional_gain,feedback_integral_gain,feedback_derivative_gain,feedback_propotional_gain_xpr, feedback_integral_gain_xpr, feedback_derivative_gain_xpr,cryopump_power,puff_slope, density_source, ener_source_e, ener_source_ee, sigma_source, fluxg_trunc, part_source,ener_source,&
  & diff_k_min, diff_k_max, k_max, Zeff,Pohmic, Tbg, bcflags, bohmth,&
    &bohm_density_thresh,bohm_energy_thresh,Gmbohm, Gmbohme, a, Mref, tie, diff_pari, diff_pare, diff_pot, epn, etapar, Potfloat,diagsource, c_fli, c_fle, T_fluxlim_maxi, T_fluxlim_maxe,&
    &core_heat_conduction_mode,&
    &neutral_flux_limiter_mode,neutral_flux_limiter_tn_source,neutral_flux_limiter_tn_eV,&
    &neutral_flux_limiter_eps,neutral_flux_limiter_fs_fraction,neutral_flux_limiter_fs_flux_min,&
    &ionization_ion_energy_fraction, heating_ion_fraction
#endif
  NAMELIST /UTILS_LST/ PRINTint, dotiming, freqdisp, freqsave, balance_diagnostics_mode,residual_diagnostics_mode, line_integrated_density_diagnostics
  NAMELIST /LSSOLV_LST/ sollib, lstiming, kspitrace, rtol, atol, kspitmax, igz, rprecond,Nrprecond, kspnorm, kspmethd, pctype, gmresres,mglevels, mgtypeform,mgcycletype,itmax, itrace, rest, istop, tol, kmethd, ptype,&
       &petsc_factor_solver, coo_assembly,&
       &smther, jsweeps,&
       &novr, restr, prol, solve, fill, thrsol, smther2, jsweeps2, novr2, restr2, prol2, solve2, fill2, thrsol2, mlcycle,&
       &outer_sweeps, maxlevs, csize, aggr_prol, par_aggr_alg, aggr_ord, aggr_filter, mncrratio, athres,&
       &csolve, csbsolve, cmat, cfill, cthres, cjswp

  ! preallocate adaptivity arrays after specification statements
  ALLOCATE(param_est(1000))
  ALLOCATE(n_quant_ind(1000))
  ALLOCATE(gradient_fields(SIZE(n_quant_ind)))
  CALL set_namelist_defaults()
  CALL reset_density_diagnostics()

  uinput = 100
  OPEN (uinput, file='param.txt', status='unknown')
  READ (uinput, SWITCH_LST)
  READ (uinput, INPUT_LST)
#ifdef TOR3D
  supports_element_flux_direction = .FALSE.
#else
  supports_element_flux_direction = testcase >= 50 .AND. testcase <= 59 .AND. axisym .AND. &
       .NOT. RMP .AND. .NOT. Ripple .AND. field_from_grid .AND. compute_from_flux
#endif
  IF (.NOT. supports_element_flux_direction .AND. field_direction_from_element_flux) THEN
     ! The grid and flux switches are themselves in INPUT_LST. Read it with the
     ! ineligible default to distinguish an omitted key from an explicit request.
     field_direction_from_element_flux = .FALSE.
     REWIND (uinput)
     READ (uinput, SWITCH_LST)
     READ (uinput, INPUT_LST)
     IF (field_direction_from_element_flux) &
          ERROR STOP 'field_direction_from_element_flux requires an unperturbed axisymmetric 2D flux-derived grid equilibrium'
  ENDIF
  READ (uinput, NUMER_LST)
  READ (uinput, ADAPT_LST)
  READ (uinput, GEOM_LST)
  READ (uinput, MAGN_LST)
  READ (uinput, TIME_LST)
  ! Modes 1 and 3 control a particle rate. Mode 2 controls a recycling fraction.
  IF (target_variable == 1 .OR. target_variable == 3) THEN
     feedback_propotional_gain = 100.d0
     feedback_derivative_gain = 12.d0
  ENDIF
#if defined(TEMPERATURE) && !defined(TOR3D)
  IF (field_from_grid .AND. ((testcase >= 50 .AND. testcase <= 59) .OR. testcase == 85)) &
       core_heat_conduction_mode = 'mean_free_path'
#endif
  READ (uinput, PHYS_LST)
#ifndef TEMPERATURE
  IF (logrho) balance_diagnostics_mode = 'off'
#endif
#ifdef TOR3D
  IF (testcase < 10) residual_diagnostics_mode = 'off' ! Manufactured Convergence driver
#endif
  READ (uinput, UTILS_LST)
  READ (uinput, LSSOLV_LST)
  CALL read_optional_groups(uinput, bcflags)
  CALL resolve_time_defaults()
  CLOSE (uinput)

  IF (testcase == 85) THEN
     IF (MPIvar%glob_id == 0 .AND. printint > 0) &
          WRITE(6,*) 'WARNING: testcase=85 is deprecated. Use testcase=54 with the same 3D field file.'
     testcase = 54
  ELSEIF (testcase >= 80 .AND. testcase <= 89) THEN
     IF (MPIvar%glob_id == 0) &
          WRITE(6,*) 'ITER testcases 80-84 and 86-89 have been removed; configure sources explicitly.'
     STOP 1
  ENDIF
  ! Older decks often include unused case 52 coefficients even for case 54.
  ! Warn only where the previous model selected a retired volume source.
#ifdef TOR3D
  retired_source = testcase == 51 .OR. testcase == 53 .OR. testcase == 55
#if defined(TEMPERATURE) || !defined(NEUTRAL)
  retired_source = retired_source .OR. testcase == 52
#endif
#else
  retired_source = testcase == 52 .AND. density_source /= 0.d0
#ifdef TEMPERATURE
  retired_source = retired_source .OR. testcase == 61 .OR. testcase == 62 .OR. &
       (testcase == 52 .AND. (ener_source_e /= 0.d0 .OR. ener_source_ee /= 0.d0))
#endif
#endif
  IF (retired_source .AND. MPIvar%glob_id == 0) WRITE(6,'(A,I0,A)') &
       'WARNING: testcase=', testcase, ' no longer applies its legacy volume source. Configure sources explicitly.'

  IF (ALLOCATED(input%gaussian_sources)) THEN
     IF (testcase < 50 .OR. testcase > 79) &
          ERROR STOP 'GAUSSIAN_SOURCE_LST requires a physical toroidal testcase'
#ifndef TEMPERATURE
     IF (logrho .AND. ANY(input%gaussian_sources%particle_rate /= 0.d0)) &
          ERROR STOP 'GAUSSIAN_SOURCE_LST particle_rate requires conservative density (logrho=F)'
#endif
  ENDIF
#ifdef KEQUATION
  ! The k radius is defined only for the 50-69 coordinate conventions.
  IF (testcase < 50 .OR. testcase > 69) THEN
     IF (MPIvar%glob_id == 0) &
          WRITE(6,*) 'k-equation builds require testcase in 50-69. Received:', testcase
     STOP 1
  ENDIF
#endif

  IF (ANY(bcflags == 6)) THEN
     IF (MPIvar%glob_id == 0) &
          WRITE(6,*) 'Boundary condition 6 (ITER core) has been removed; select a supported boundary condition explicitly.'
     STOP 1
  ENDIF
  IF (bohmtypebc /= 0) THEN
     IF (MPIvar%glob_id == 0) &
          WRITE(6,*) 'Alternate Bohm boundary conditions have been removed; omit bohmtypebc or set it to 0. Received:', bohmtypebc
     STOP 1
  ENDIF

  IF (saveTau) THEN
     IF (MPIvar%glob_id == 0) &
          WRITE(6,*) 'saveTau output has been removed; omit saveTau or set it to .false.'
     STOP 1
  ENDIF
  IF (limrho /= 0) THEN
     IF (MPIvar%glob_id == 0) &
          WRITE(6,*) 'limrho has been removed; omit limrho or set it to 0. Received:', limrho
     STOP 1
  ENDIF

  adaptive_continuation = time_mode == 'adaptive' .AND. psdtime
  IF (diffred == time_input_unset) diffred = MERGE(0.5d0, 1.d0, adaptive_continuation)
  CALL configure_time_input()
  IF (time_mode /= 'legacy' .AND. .NOT.adaptive_continuation .AND. (target_variable < 0 .OR. target_variable > 3)) THEN
     IF (MPIvar%glob_id == 0) WRITE(6,*) 'Physical-time target_variable must be 0, 1, 2 or 3'
     STOP 1
  ENDIF

#ifdef TOR3D
  IF (target_variable /= 0) THEN
     IF (npartor /= 1) ERROR STOP '3D density feedback requires npartor=1'
     IF (.NOT. ieee_is_finite(tmax) .OR. tmax <= 0.d0 .OR. ntor < 1) &
          ERROR STOP '3D density feedback requires a positive toroidal span and sector count'
  ENDIF
#endif

  IF (sollib == 3 .AND. LEN_TRIM(petsc_factor_solver) > 0) THEN
     IF (pctype /= 'PCLU') THEN
        IF (MPIvar%glob_id == 0) PRINT *, 'petsc_factor_solver requires pctype = PCLU'
        STOP 1
     ENDIF
  ENDIF

  IF (sollib == 3 .AND. pctype == 'PCMG' .AND. mglevels < 1) ERROR STOP 'PETSc mglevels must be positive'
  IF (sollib == 3 .AND. pctype == 'PCMG' .AND. mglevels > 1) THEN
#ifdef TOR3D
     IF (npartor /= 1) ERROR STOP '3D PETSc polynomial multigrid currently requires npartor = 1'
#endif
     IF (mgtypeform < 1 .OR. mgtypeform > 4) ERROR STOP 'PETSc mgtypeform must be 1 through 4'
     IF (mgcycletype < 1 .OR. mgcycletype > 2) ERROR STOP 'PETSc mgcycletype must be 1 (V) or 2 (W)'
     IF ((kspmethd /= 'KSPFGMRES' .AND. kspmethd /= 'KSPGMRES') .OR. kspnorm /= 2) &
          ERROR STOP 'PETSc polynomial multigrid requires KSPFGMRES or KSPGMRES with kspnorm = 2'
     IF (kspmethd == 'KSPGMRES' .AND. gmresres < 1) ERROR STOP 'PETSc gmresres must be positive'
     IF (rprecond == 2 .AND. Nrprecond < 1) ERROR STOP 'PETSc Nrprecond must be positive for periodic reuse'
  ENDIF

  ! In moving-equilibrium runs nts is the final global step, not a count of
  ! additional steps after a restart. Histories are indexed by that step.
  IF (time_mode == 'legacy' .AND. ME .AND. nts .LT. 1) THEN
     IF (MPIvar%glob_id .EQ. 0) WRITE (6, *) 'ME final step nts must be positive: ', nts
     STOP 1
  ENDIF

#ifndef TEMPERATURE
  IF (transport_1d) ERROR STOP 'Reduced 1D transport requires a temperature model'
  IF (import_diffusion_1D) ERROR STOP 'import_diffusion_1D requires a temperature model'
#endif
  IF (import_diffusion_1D .AND. LEN_TRIM(diffusion_1D_path) == 0) ERROR STOP 'Missing diffusion_1D_path'
#ifdef TOR3D
  IF (transport_1d .OR. import_diffusion_1D) THEN
     IF (.NOT. axisym .OR. Ripple .OR. RMP) &
          ERROR STOP 'Reduced 1D transport in 3D requires an unperturbed axisymmetric equilibrium'
     IF (npartor /= 1) ERROR STOP 'Reduced 1D transport in 3D requires npartor=1'
  ENDIF
#endif

  ! Resolve the optional split before dimensional inputs are scaled.
  IF (.NOT. ieee_is_finite(heating_power) .OR. heating_power < 0.d0) THEN
     PRINT *, 'heating_power must be finite and non-negative [W]: ', heating_power
     STOP 1
  ENDIF
  IF (heating_ion_fraction == heating_ion_fraction_unset) THEN
     SELECT CASE (heating_equation)
     CASE (3)
        heating_ion_fraction = 1.d0
     CASE (4)
        heating_ion_fraction = 0.d0
     CASE DEFAULT
        IF (heating_power > 0.d0) THEN
           PRINT *, 'heating_equation must be 3 or 4 when heating_ion_fraction is omitted'
           STOP 1
        ENDIF
        heating_ion_fraction = 0.d0
     END SELECT
  ENDIF
  IF (.NOT. ieee_is_finite(heating_ion_fraction) .OR. &
       &heating_ion_fraction < 0.d0 .OR. heating_ion_fraction > 1.d0) THEN
     PRINT *, 'heating_ion_fraction must be finite and in [0,1]: ', heating_ion_fraction
     STOP 1
  ENDIF
  IF (heating_power > 0.d0) THEN
     IF (.NOT. ieee_is_finite(heating_dr) .OR. .NOT. ieee_is_finite(heating_dz)) THEN
        PRINT *, 'Active Gaussian heating requires finite heating_dr and heating_dz [m]'
        STOP 1
     ENDIF
     IF (.NOT. ieee_is_finite(heating_sigmar) .OR. &
          &.NOT. ieee_is_finite(heating_sigmaz) .OR. &
          &heating_sigmar <= 0.d0 .OR. heating_sigmaz <= 0.d0) THEN
        PRINT *, 'Active Gaussian heating requires finite, positive heating_sigmar and heating_sigmaz [m]'
        STOP 1
     ENDIF
  ENDIF

  valid_wall_recycling = ieee_is_finite(Re_n)
  IF (valid_wall_recycling) valid_wall_recycling = Re_n >= 0.d0 .AND. Re_n <= 1.d0
  IF (.NOT. valid_wall_recycling) THEN
     PRINT *, 'Re_n must be finite and in [0,1]: ', Re_n
     STOP 1
  ENDIF
  valid_wall_recycling = ieee_is_finite(Re_n_pump)
  IF (valid_wall_recycling) valid_wall_recycling = Re_n_pump >= 0.d0 .AND. Re_n_pump <= 1.d0
  IF (.NOT. valid_wall_recycling) THEN
     PRINT *, 'Re_n_pump must be finite and in [0,1]: ', Re_n_pump
     STOP 1
  ENDIF
#if !defined(NEUTRAL) || !defined(TEMPERATURE)
  IF (Re_n < 1.d0 .OR. Re_n_pump < 1.d0) THEN
     PRINT *, 'Neutral wall absorption requires a temperature neutral model.'
     STOP 1
  ENDIF
#endif

  ! Preserve the legacy floor when the deck supplies only the upper bound.
  IF (diff_nn == neutral_diffusion_unset) THEN
     diff_nn = 2.d8
     IF (diff_nn_min == neutral_diffusion_unset) diff_nn_min = 1.d0
  ELSEIF (diff_nn_min == neutral_diffusion_unset) THEN
     diff_nn_min = 10.d0*diff_n
  ENDIF
  IF (.NOT. ieee_is_finite(diff_nn) .OR. .NOT. ieee_is_finite(diff_nn_min)) &
       ERROR STOP 'diff_nn and diff_nn_min must be finite'
  IF (diff_nn_min < 0.d0) THEN
     PRINT *, 'diff_nn_min must be non-negative: ', diff_nn_min
     STOP 1
  ENDIF
  IF (diff_nn_min > diff_nn) THEN
     PRINT *, 'diff_nn_min must not exceed diff_nn: ', diff_nn_min, diff_nn
     STOP 1
  ENDIF
  IF (neutralp_ti_supp_eV < 0.d0) THEN
     PRINT *, 'neutralp_ti_supp_eV must be non-negative: ', neutralp_ti_supp_eV
     STOP
  ENDIF
  IF (ionization_ion_energy_fraction < 0.d0 .OR. &
       &ionization_ion_energy_fraction > 1.d0) THEN
     PRINT *, 'ionization_ion_energy_fraction must be in [0,1]: ', &
          &ionization_ion_energy_fraction
     STOP
  ENDIF
  core_heat_conduction_mode = TRIM(ADJUSTL(core_heat_conduction_mode))
  SELECT CASE (core_heat_conduction_mode)
  CASE ('off', 'neoclassical', 'mean_free_path')
  CASE DEFAULT
     ERROR STOP 'core_heat_conduction_mode must be off, neoclassical or mean_free_path'
  END SELECT
  IF (core_heat_conduction_mode /= 'off') THEN
#if !defined(TEMPERATURE) || defined(TOR3D)
     ERROR STOP 'Core conductivity correction is implemented for 2D temperature models'
#endif
     IF (.NOT.field_from_grid) &
          ERROR STOP 'Closed-surface heat geometry currently uses an equilibrium grid'
     IF (ABS(epn-2.5d0)>1.d-12) ERROR STOP 'Core conductivity correction requires epn=2.5'
  ENDIF
  neutral_flux_limiter_mode = TRIM(ADJUSTL(neutral_flux_limiter_mode))
  SELECT CASE (neutral_flux_limiter_mode)
  CASE ('off', 'lagged_flux_limiter')
  CASE DEFAULT
     PRINT *, 'Unknown neutral_flux_limiter_mode: ', TRIM(neutral_flux_limiter_mode)
     PRINT *, 'Allowed values: off, lagged_flux_limiter'
     STOP
  END SELECT
#if defined(NEUTRAL) && !defined(TEMPERATURE)
  IF (neutral_flux_limiter_mode /= 'off' .OR. neutral_flux_limiter_save_diagnostics .OR. &
       &neutral_flux_limiter_save_2d) ERROR STOP 'The neutral flux limiter requires a thermal neutral model.'
#endif
  neutral_flux_limiter_tn_source = TRIM(ADJUSTL(neutral_flux_limiter_tn_source))
  neutral_flux_limiter_tn_source_id = &
       parse_neutral_tn_source(neutral_flux_limiter_tn_source)
  SELECT CASE (neutral_flux_limiter_tn_source_id)
  CASE (neutral_tn_source_ti)
     IF (neutral_flux_limiter_tn_eV < 0.d0) THEN
        PRINT *, 'neutral_flux_limiter_tn_eV must be non-negative: ', neutral_flux_limiter_tn_eV
        STOP
     ENDIF
  CASE (neutral_tn_source_fixed)
     IF (neutral_flux_limiter_tn_eV <= 0.d0) THEN
        PRINT *, 'neutral_flux_limiter_tn_eV must be positive for fixed Tn: ', neutral_flux_limiter_tn_eV
        STOP
     ENDIF
  CASE (neutral_tn_source_invalid)
     PRINT *, 'Unknown neutral_flux_limiter_tn_source: ', TRIM(neutral_flux_limiter_tn_source)
     PRINT *, 'Allowed values: ti, fixed'
     STOP
  END SELECT
  IF (neutral_flux_limiter_eps < 0.d0) THEN
     PRINT *, 'neutral_flux_limiter_eps must be non-negative: ', neutral_flux_limiter_eps
     STOP
  ENDIF
  IF (neutral_flux_limiter_fs_fraction < 0.d0) THEN
     PRINT *, 'neutral_flux_limiter_fs_fraction must be non-negative: ', neutral_flux_limiter_fs_fraction
     STOP
  ENDIF
  IF (neutral_flux_limiter_fs_flux_min < 0.d0) THEN
     PRINT *, 'neutral_flux_limiter_fs_flux_min must be non-negative: ', neutral_flux_limiter_fs_flux_min
     STOP
  ENDIF
  balance_diagnostics_mode = TRIM(ADJUSTL(balance_diagnostics_mode))
  balance_diagnostics_mode_id = &
       parse_balance_diagnostics_mode(balance_diagnostics_mode)
  IF (balance_diagnostics_mode_id == balance_mode_invalid) THEN
     PRINT *, 'Unknown balance_diagnostics_mode: ', &
          TRIM(balance_diagnostics_mode)
     PRINT *, 'Allowed values: off, summary, equations, detailed'
     STOP
  ENDIF
  IF (balance_diagnostics_mode_id /= balance_mode_off) THEN
#if !defined(NGAMMA) || defined(VORTICITY)
     PRINT *, 'Balance diagnostics require a supported plasma density and parallel momentum model.'
     STOP 1
#elif !defined(TEMPERATURE)
     IF (logrho) THEN
        PRINT *, 'Isothermal balance diagnostics require conservative density input (logrho=F).'
        STOP 1
     ENDIF
#endif
#ifdef TOR3D
     IF (npartor /= 1) THEN
        PRINT *, '3D balance diagnostics require npartor=1.'
        STOP 1
     ENDIF
#endif
  ENDIF
  CALL balance_diag%configure(balance_diagnostics_mode_id)
  IF (ANY(density_chord /= density_chord_unset)) THEN
     IF (ANY(density_chord == density_chord_unset) .OR. ANY(.NOT. ieee_is_finite(density_chord))) THEN
        PRINT *, 'density_chord requires four finite coordinates: R1, Z1, R2, Z2 in metres'
        STOP 1
     ENDIF
     IF (NORM2(density_chord(3:4)-density_chord(1:2)) <= 0.d0) THEN
        PRINT *, 'density_chord endpoints must be distinct'
        STOP 1
     ENDIF
  ENDIF
  IF (line_integrated_density_diagnostics) THEN
#ifdef TOR3D
     PRINT *, 'LCFS density diagnostics require a 2D build'
     STOP 1
#endif
     IF (.NOT. field_from_grid) THEN
        PRINT *, 'LCFS density diagnostics require a rectangular-grid equilibrium'
        STOP 1
     ENDIF
  ENDIF
  CALL hdg_residual%configure(residual_diagnostics_mode)
  SELECT CASE(TRIM(newton_convergence))
  CASE('update','residual','both')
  CASE DEFAULT
    ERROR STOP 'newton_convergence must be update, residual or both'
  END SELECT
  IF(.NOT.ieee_is_finite(residual_atol).OR..NOT.ieee_is_finite(residual_rtol)) &
       ERROR STOP 'Residual tolerances require finite atol>=0 and 0<=rtol<1'
  IF(residual_atol<0.d0.OR.residual_rtol<0.d0.OR.residual_rtol>=1.d0) &
       ERROR STOP 'Residual tolerances require finite atol>=0 and 0<=rtol<1'
  IF(residual_atol==0.d0.AND.residual_rtol==0.d0)ERROR STOP 'At least one residual tolerance must be positive'
  IF(ANY(.NOT.ieee_is_finite(residual_scales))) &
       ERROR STOP 'residual_scales must be finite and positive'
  IF(ANY(residual_scales<=0.d0)) &
       ERROR STOP 'residual_scales must be finite and positive'
#ifdef TOR3D
  IF(npartor/=1.AND.(hdg_residual%get_mode()/='off'.OR.TRIM(newton_convergence)/='update')) &
       ERROR STOP '3D HDG residual reporting and convergence require npartor=1'
#endif
  numer%newton_convergence=newton_convergence
  SELECT CASE(TRIM(newton_formulation))
  CASE('absolute','incremental')
  CASE DEFAULT
    ERROR STOP 'newton_formulation must be absolute or incremental'
  END SELECT
#ifdef TOR3D
  IF(npartor/=1.AND.TRIM(newton_formulation)=='incremental') &
       ERROR STOP '3D incremental Newton requires npartor=1'
#endif
  numer%newton_formulation=newton_formulation
  numer%residual_atol=residual_atol;numer%residual_rtol=residual_rtol
  numer%residual_scales=residual_scales

  ! Storing at the right place
  switch%steady           = steady
#ifdef WITH_METIS
  switch%dd_metis         = dd_metis .AND. MPIvar%glob_size > 1
#else
  switch%dd_metis         = .FALSE.
  IF (dd_metis .AND. MPIvar%glob_size > 1 .AND. MPIvar%glob_id == 0 .AND. printint > 0) &
       WRITE(*,'(A)') 'METIS support is unavailable in this build. Using geometric partitioning.'
#endif
  switch%read_gmsh        = read_gmsh
  switch%readMeshFromSol  = readMeshFromSol
  switch%set_2d_order     = set_2d_order
  switch%order_2d         = order_2d
  switch%axisym           = axisym
  switch%init             = init
  switch%driftdia         = driftdia
  switch%driftexb         = driftexb
  switch%testcase         = testcase
  switch%ohmicsrc         = OhmicSrc
  switch%ME               = ME
  switch%diff_reverse_Ip = diff_reverse_Ip
  switch%target_variable   = target_variable
  switch%RMP              = RMP
  switch%Ripple           = Ripple
  switch%psdtime          = psdtime
  switch%diffred_min_decrement = diffred_min_decrement
  switch%diffred          = diffred
  switch%shockcp          = shockcp
  switch%difcor           = difcor
  switch%thresh           = thresh
  switch%filter           = filter
  switch%ckeramp          = ckeramp
  switch%saveNR           = saveNR
  switch%saveNR_debug     = saveNR_debug
  switch%transport_1d = transport_1d
  switch%gmsh2h5          = gmsh2h5
  switch%fixdPotLim       = fixdPotLim
  switch%dirivortcore     = dirivortcore
  switch%dirivortlim      = dirivortlim
  switch%convvort         = convvort
  switch%pertini          = pertini
  switch%logrho           = logrho
  switch%flux_limiter     = flux_limiter
  switch%bxgradb          = bxgradb
  switch%external_heating = external_heating
  switch%impurity_radiation = impurity_radiation
  switch%import_diffusion_1D = import_diffusion_1D
  switch%neutral_perpendicular_diffusion = neutral_perpendicular_diffusion
  switch%neutral_wall_sources_in_elements = neutral_wall_sources_in_elements
  switch%neutral_flux_limiter = &
       &neutral_flux_limiter_mode == 'lagged_flux_limiter'
  switch%neutral_flux_limiter_save_diagnostics = neutral_flux_limiter_save_diagnostics .OR. neutral_flux_limiter_save_2d
  input%field_path        = TRIM(ADJUSTL(field_path))
  input%field_dimensions  = field_dimensions
  input%field_from_grid   = field_from_grid
  input%compute_from_flux = compute_from_flux
  input%field_direction_from_element_flux = field_direction_from_element_flux
  ! Accepted only so old namelists remain readable.
  IF (divide_by_2pi .AND. MPIvar%glob_id == 0) WRITE(6,'(A)') &
       'WARNING: divide_by_2pi is obsolete and ignored; provide cocos when reference fitting is unavailable.'
  input%jtor_path         = TRIM(ADJUSTL(jtor_path))
  input%jtor_dimensions   = jtor_dimensions
  input%external_heating_path = TRIM(ADJUSTL(external_heating_path))
  input%external_heating_from_grid = external_heating_from_grid
  input%save_folder       = TRIM(ADJUSTL(save_folder))
  input%puff_path        = TRIM(ADJUSTL(puff_path))
  input%target_density_path = TRIM(ADJUSTL(target_density_path))
  input%density_chord = 0.d0
  IF (ANY(density_chord /= density_chord_unset)) input%density_chord = density_chord
  utils%line_integrated_density_diagnostics = line_integrated_density_diagnostics
  input%target_density_xpr_path = TRIM(ADJUSTL(target_density_xpr_path))
  input%target_density_dimension = target_density_dimension
  input%target_density_xpr_dimension = target_density_xpr_dimension
  input%impurity_concentration_path = ''
  input%impurity_concentration_dimension = 0
  input%zeff_path         = TRIM(ADJUSTL(zeff_path))
  input%zeff_dimension    = zeff_dimension
  input%puff_dimension   = puff_dimension
  input%diffusion_1D_path = TRIM(ADJUSTL(diffusion_1D_path))
  input%transport_model_path = TRIM(ADJUSTL(transport_model_path))
  input%impurity_model_path = TRIM(ADJUSTL(impurity_model_path))
  numer%tau               = tau
  numer%nrp               = nrp
  numer%tNR               = tNR
  numer%tTM               = tTM
  numer%div               = div
  numer%sc_coe            = sc_coe
  numer%sc_sen            = sc_sen
  numer%dc_coe            = dc_coe
  numer%thr               = thr
  numer%thrpre            = thrpre
#ifdef TEMPERATURE
  SELECT CASE (stab)
  CASE (stab_prescribed,stab_automatic)
  CASE DEFAULT
     IF (MPIvar%glob_id == 0) WRITE(6,'(A)') &
          'stab must be 1 (prescribed diagonal tau) or 2 (automatic diagonal tau)'
     STOP 1
  END SELECT
#else
  IF (stab < stab_prescribed .OR. stab >= 6) THEN
     IF (MPIvar%glob_id == 0) WRITE(6,'(A)') &
          'Select stab=1 (prescribed diagonal tau) or a model-specific diagonal choice in 2-5'
     STOP 1
  ENDIF
#endif
  numer%stab              = stab
  IF (.NOT.ieee_is_finite(newton_backtrack_min) .OR. newton_backtrack_min <= 0.d0 .OR. newton_backtrack_min > 1.d0) &
       ERROR STOP 'newton_backtrack_min must be in (0,1]'
#if !defined(TEMPERATURE) || defined(TOR3D)
  IF (newton_positivity_backtracking) ERROR STOP 'Newton positivity backtracking requires 2D temperature equations'
#endif
  numer%newton_positivity_backtracking = newton_positivity_backtracking
  numer%check_neutral_positivity = check_neutral_positivity
  numer%newton_backtrack_min = newton_backtrack_min
  numer%dumpnr            = dumpnr_min
  numer%dumpnr_min        = dumpnr_min
  numer%dumpnr_max        = dumpnr_max
  numer%dumpnr_width      = dumpnr_width
  numer%dumpnr_n0         = dumpnr_n0
  numer%ntor              = ntor
  numer%ptor              = ptor
  numer%tmax              = tmax
  numer%npartor           = npartor
  numer%exbdump           = exbdump
  numer%neutralp_lambda   = neutralp_lambda
  adapt%adaptivity        = adaptivity
  IF (max_elements .LT. 0) ERROR STOP 'max_elements must be nonnegative (0 leaves mesh size unlimited)'
  adapt%max_elements      = max_elements
  IF (max_boundary_repairs<0) ERROR STOP 'max_boundary_repairs must be nonnegative'
  adapt%max_boundary_repairs = max_boundary_repairs
  IF (.NOT.ieee_is_finite(mesh_size_min) .OR. .NOT.ieee_is_finite(mesh_size_max) .OR. &
       mesh_size_min<=0.d0 .OR. mesh_size_max<mesh_size_min) &
       ERROR STOP 'Adaptive mesh bounds require finite 0 < mesh_size_min <= mesh_size_max in metres'
  adapt%mesh_size_min = mesh_size_min
  adapt%mesh_size_max = mesh_size_max
  IF (.NOT. ieee_is_finite(projection_recovery_distance_ratio) .OR. &
      projection_recovery_distance_ratio .LT. 0.d0) THEN
     ERROR STOP 'projection_recovery_distance_ratio must be finite and nonnegative'
  ENDIF
  IF (align_mesh) THEN
     IF (.NOT.ieee_is_finite(alignment_max_stretch) .OR. alignment_max_stretch<1.d0) &
          ERROR STOP 'alignment_max_stretch must be finite and at least one'
  ENDIF
  adapt%align_mesh = align_mesh .AND. alignment_max_stretch>1.d0
#if !defined(TEMPERATURE) || defined(TOR3D)
  IF (velocity_local_sound) ERROR STOP 'velocity_local_sound requires a 2D temperature model'
  IF (limit_transfer) ERROR STOP 'limit_transfer requires a 2D temperature model'
#endif
  IF (evaluator<0 .OR. evaluator>evaluator_gradient_estimator) ERROR STOP 'Unknown adaptivity evaluator'
  IF (uses_gradient_sizing(evaluator)) THEN
     IF (.NOT.ieee_is_finite(gradient_spacing_ratio) .OR. gradient_spacing_ratio<=0.d0) &
          ERROR STOP 'Gradient sizing requires a positive finite gradient_spacing_ratio'
     IF (shockcp_adapt<0 .OR. shockcp_adapt>2) ERROR STOP 'Gradient sizing supports shockcp_adapt=0, 1 or 2'
  ENDIF
  IF (ALLOCATED(adapt%gradient_fields)) DEALLOCATE(adapt%gradient_fields)
  IF (adapt%align_mesh .OR. uses_gradient_sizing(evaluator)) THEN
#ifndef TEMPERATURE
     ERROR STOP 'Gradient adaptivity requires a temperature model'
#endif
     adapt%gradient_fields = PACK(gradient_fields,gradient_fields/=0)
  ENDIF
  adapt%gradient_spacing_ratio = gradient_spacing_ratio
  adapt%alignment_max_stretch = alignment_max_stretch
  adapt%velocity_local_sound = velocity_local_sound
  adapt%limit_transfer = limit_transfer
  adapt%repair_initial_mesh = repair_initial_mesh
  adapt%projection_recovery_distance_ratio = projection_recovery_distance_ratio
  adapt%shockcp_adapt     = shockcp_adapt
#ifdef TEMPERATURE
  ! Resolve list defaults after the read so shorter user lists have no inherited tail.
  IF (ALL(param_est == -1)) param_est(1:SIZE(default_adapt_fields)) = default_adapt_fields
  IF (ALL(n_quant_ind == -1)) n_quant_ind(1:SIZE(default_adapt_fields)) = default_adapt_fields
#endif
  num_param_est        = COUNT(param_est /= -1)
  adapt%param_est         = param_est(1:num_param_est)
  adapt%evaluator         = evaluator
  adapt%difference        = difference
  adapt%thr_ind           = thr_ind
  adapt%quant_ind         = quant_ind
  num_n_quant_ind    = COUNT(n_quant_ind /= -1)
  adapt%n_quant_ind       = n_quant_ind(1:num_n_quant_ind)
  adapt%tol_est           = tol_est
  adapt%time_adapt        = time_adapt
  adapt%NR_adapt          = NR_adapt
  adapt%freq_t_adapt      = freq_t_adapt
  adapt%freq_NR_adapt     = freq_NR_adapt
  adapt%div_adapt         = div_adapt
  IF (max_divergence_refinements .LT. 0) THEN
     ERROR STOP 'max_divergence_refinements must be nonnegative (0 disables divergence retries)'
  ENDIF
  adapt%max_divergence_refinements = max_divergence_refinements
  adapt%rest_adapt        = rest_adapt
  adapt%osc_adapt         = osc_adapt
  IF (max_oscillation_refinements .LT. 0) THEN
     ERROR STOP 'max_oscillation_refinements must be nonnegative (0 allows no oscillation retries)'
  ENDIF
  adapt%max_oscillation_refinements = max_oscillation_refinements
  adapt%osc_tol           = osc_tol
  adapt%osc_check         = osc_check

  IF (switch%transport_1d) CALL read_transport_model_input()
  adapt%geometry_path     = TRIM(ADJUSTL(geometry_path))
  geom%R0                 = R0
  geom%q                  = q
  magn%amp_rmp            = amp_rmp
  magn%nbCoils_rmp        = nbCoils_rmp
  magn%torElongCoils_rmp  = torElongCoils_rmp
  magn%parite             = parite
  magn%nbRow              = nbRow
  magn%amp_ripple         = amp_ripple
  magn%nbCoils_ripple     = nbCoils_ripple
  magn%triang             = triang
  magn%ellip              = ellip
  time%dt0                = dt0
  time%nts                = nts
  time%t_final            = t_final
  time%t_start            = t_start
  time%mode               = time_mode
  ! Diffusion continuation uses the step-count clock and pseudo-time restart semantics.
  time%legacy_input       = time_mode == 'legacy' .OR. adaptive_continuation
  IF (time_mode == 'legacy') THEN
     time%mode = 'fixed'
     IF (ME) time%mode = 'prescribed'
  ENDIF
  time%units              = time_units
  time%dt_reduce_on_failure = dt_reduce_on_failure
  time%dt_grow_on_easy     = dt_grow_on_easy
  time%newton_predictor    = newton_predictor
  time%newton_predictor_rate_limit = newton_predictor_rate_limit
  time%dt_min             = dt_min
  time%dt_max             = dt_max
  time%dt_growth_factor   = dt_growth_factor
  time%dt_growth_easy_steps = dt_growth_easy_steps
  time%growth            = Time_growth_history_type()
  IF (ALLOCATED(time%pending_times)) DEALLOCATE(time%pending_times)
  time%tsw                = tsw
  time%tis                = tis
  phys%diff_n             = diff_n
  phys%diff_u             = diff_u
  phys%diff_e             = diff_e
  phys%diff_ee            = diff_ee
  phys%diff_vort          = diff_vort
  phys%diff_nn            = diff_nn
  phys%diff_nn_min        = diff_nn_min
  phys%neutralp_ti_supp   = neutralp_ti_supp_eV
  phys%ionization_ion_energy_fraction = ionization_ion_energy_fraction
  phys%neutral_flux_limiter_mode = neutral_flux_limiter_mode
  phys%neutral_flux_limiter_tn_source = neutral_flux_limiter_tn_source
  phys%neutral_flux_limiter_tn_source_id = neutral_flux_limiter_tn_source_id
  phys%neutral_flux_limiter_tn = neutral_flux_limiter_tn_eV
  phys%neutral_flux_limiter_eps = neutral_flux_limiter_eps
  phys%neutral_flux_limiter_fs_fraction = neutral_flux_limiter_fs_fraction
  phys%neutral_flux_limiter_fs_flux_min = neutral_flux_limiter_fs_flux_min
  phys%I_0                = I_0
  phys%heating_power      = heating_power
  phys%heating_ion_fraction = heating_ion_fraction
  phys%heating_dr         = heating_dr
  phys%heating_dz         = heating_dz
  phys%heating_sigmar     = heating_sigmar
  phys%heating_sigmaz     = heating_sigmaz
  phys%heating_equation   = heating_equation
  phys%Re                 = Re
  phys%Re_pump            = Re_pump
  phys%Re_n               = Re_n
  phys%Re_n_pump          = Re_n_pump
  phys%apply_trim         = apply_trim
  phys%recycle_plasma_diffusion = recycle_plasma_diffusion
  phys%bohm_momentum_always_include_diffusion = bohm_momentum_always_include_diffusion
  phys%cryopump_power     = cryopump_power
  phys%puff               = puff
  IF (switch%impurity_radiation) CALL read_impurity_radiation_input()
  phys%feedback_propotional_gain = feedback_propotional_gain
  phys%feedback_integral_gain = feedback_integral_gain
  phys%feedback_derivative_gain = feedback_derivative_gain
  phys%feedback_propotional_gain_xpr = feedback_propotional_gain_xpr
  phys%feedback_integral_gain_xpr = feedback_integral_gain_xpr
  phys%feedback_derivative_gain_xpr = feedback_derivative_gain_xpr
#ifdef KEQUATION
  phys%diff_k_min         = diff_k_min
  phys%diff_k_max         = diff_k_max
  phys%k_max              = k_max
#endif
  phys%Zeff               = Zeff
  IF (Pohmic /= legacy_pohmic_unset .AND. MPIvar%glob_id == 0) WRITE(6,'(A)') &
       'WARNING: Pohmic is obsolete and ignored. Set Zeff for Ohmic heating.'
  phys%Tbg                = Tbg
  phys%bcflags            = bcflags
  phys%bohmth             = bohmth
  IF (.NOT.ieee_is_finite(bohm_density_thresh) .OR. bohm_density_thresh<0.d0) &
       ERROR STOP 'bohm_density_thresh must be finite and nonnegative'
  phys%bohm_density_thresh = bohm_density_thresh
  phys%bohm_energy_thresh = bohm_energy_thresh
#if defined(TEMPERATURE) && !defined(TOR3D)
  IF (.NOT. ieee_is_finite(bohm_energy_thresh) .OR. bohm_energy_thresh<0.d0) &
       ERROR STOP 'bohm_energy_thresh must be finite and nonnegative'
  IF (.NOT. ieee_is_finite(bohmth)) ERROR STOP 'bohmth must be finite'
#endif
  phys%Gmbohm             = Gmbohm
  phys%Gmbohme            = Gmbohme
  phys%a                  = a
  phys%Mref               = Mref
  phys%tie                = tie
  phys%diff_pari          = diff_pari
  phys%diff_pare          = diff_pare
  phys%diff_pot           = diff_pot
  phys%c_fli              = c_fli
  phys%c_fle              = c_fle
  phys%core_heat_conduction_mode = core_heat_conduction_mode
  phys%T_fluxlim_maxi     = T_fluxlim_maxi
  phys%T_fluxlim_maxe     = T_fluxlim_maxe
  phys%epn                = epn
  phys%etapar             = etapar
  phys%Potfloat           = Potfloat
  phys%diagsource         = diagsource
  utils%PRINTint          = printint
  utils%timing            = dotiming
  utils%freqdisp          = freqdisp
  utils%freqsave          = freqsave
  lssolver%sollib         = sollib
  lssolver%timing         = lstiming
  lssolver%kspitrace      = kspitrace
  lssolver%rtol           = rtol
  lssolver%atol           = atol
  lssolver%kspitmax       = kspitmax
  lssolver%igz            = igz
  lssolver%rprecond       = rprecond
  lssolver%Nrprecond      = Nrprecond
  lssolver%kspnorm        = kspnorm
  lssolver%kspmethd       = kspmethd
  lssolver%pctype         = pctype
  lssolver%petsc_factor_solver = TRIM(petsc_factor_solver)
  lssolver%coo_assembly   = sollib == 3 .AND. coo_assembly
  lssolver%gmresres       = gmresres
  lssolver%mglevels       = mglevels
  lssolver%mgtypeform     = mgtypeform
  lssolver%mgcycletype    = mgcycletype
  lssolver%itmax          = itmax
  lssolver%itrace         = itrace
  lssolver%rest           = rest
  lssolver%istop          = istop
  lssolver%tol            = tol
  lssolver%kmethd         = kmethd
  lssolver%ptype          = ptype
  lssolver%smther         = smther
  lssolver%jsweeps        = jsweeps
  lssolver%novr           = novr
  lssolver%restr          = restr
  lssolver%prol           = prol
  lssolver%solve          = solve
  lssolver%fill           = fill
  lssolver%thr            = thrsol
  lssolver%smther2        = smther2
  lssolver%jsweeps2       = jsweeps2
  lssolver%novr2          = novr2
  lssolver%restr2         = restr2
  lssolver%prol2          = prol2
  lssolver%solve2         = solve2
  lssolver%fill2          = fill2
  lssolver%thr2           = thrsol2
  lssolver%mlcycle        = mlcycle
  lssolver%outer_sweeps   = outer_sweeps
  lssolver%maxlevs        = maxlevs
  lssolver%csize          = csize
  lssolver%aggr_prol      = aggr_prol
  lssolver%par_aggr_alg   = par_aggr_alg
  lssolver%aggr_ord       = aggr_ord
  lssolver%aggr_filter    = aggr_filter
  lssolver%mncrratio      = mncrratio
  lssolver%athres         = athres
  lssolver%csolve         = csolve
  lssolver%csbsolve       = csbsolve
  lssolver%cmat           = cmat
  lssolver%cfill          = cfill
  lssolver%cthres         = cthres
  lssolver%cjswp          = cjswp

  IF (switch%steady) THEN
     msg = 'Steady state simulation'
  ELSEIF (switch%psdtime) THEN
     msg = 'Pseudotime simulation for reducing diffusion'
  ELSE
     msg = 'Time advancing simulation'
  END IF
  
  ! Some checking of the inputs
  IF (.NOT. (switch%read_gmsh .OR. switch%readMeshFromSol)) THEN
       WRITE (6, *) "Error: you must choose between reading the mesh from a Gmsh file or from a solution file"
       STOP
  END IF
  IF (time%tis .GT. 6) THEN
     WRITE (6, *) "Error: wrong time integration scheme in parameters: tis=", time%tis
     STOP
  END IF
  IF (numer%dumpnr < 0. .OR. numer%dumpnr > 1.) THEN
     WRITE (6, *) "Error: wrong dumping factor for Newton-Raphson: dumpnr=", numer%dumpnr
     STOP
  END IF
  IF (switch%testcase.GE.50 .AND. .NOT.switch%axisym) THEN
     WRITE (6, *) "Error: this should be an axisymmetric simulation"
     STOP
  ENDIF
  ! Adimensionalize units and store reference values
  CALL adimensionalization()

  ! A little message for the user...
  IF (MPIvar%glob_id .EQ. 0) THEN
     PRINT *, '                                                                      '
     PRINT *, '                                                                      '
#ifdef TOR3D
     PRINT *, '------------------------  MHDG SIMULATION IN 3D ----------------------'
#else
     PRINT *, '------------------------  MHDG SIMULATION IN 2D ----------------------'
#endif
     PRINT *, '                                                                      '
#ifndef TEMPERATURE
#ifdef NEUTRAL
#ifdef KEQUATION
     PRINT *, ' MODEL: N-Gamma isothermal with neutral with k equation               '
#else
     PRINT *, ' MODEL: N-Gamma isothermal with neutral                               '
#endif
#else
     PRINT *, ' MODEL: N-Gamma isothermal                                            '
#endif
#else
#ifdef NEUTRAL
     PRINT *, ' MODEL: N-Gamma-Ti-Te with neutral                                    '
#else
     PRINT *, ' MODEL: N-Gamma-Ti-Te                                                 '
#endif
#endif
     PRINT *, '                                                                      '
     PRINT *, '----------------------------------------------------------------------'
     PRINT *, '  Simulation type: ', ADJUSTL(TRIM(msg))
     PRINT *, '----------------------------------------------------------------------'
     PRINT *, 'Parameter file loaded:'
     PRINT *, '        ***************** Geometry ****************************'
     PRINT *, '                - R0:                                                 ', R0
     PRINT *, '                - Security factor:                                    ', q
     PRINT *, '      	***************** Magnetic ****************************'
     PRINT *, '		            - RMP amplitude:                                      ', amp_rmp
     PRINT *, '		            - RMP coil number:                                    ', nbCoils_rmp
     PRINT *, '		            - RMP coil toroidal elongation:                       ', torElongCoils_rmp
     PRINT *, '		            - RMP parity:                                         ', parite
     PRINT *, '		            - RMP row number:                                     ', nbRow
     PRINT *, '		            - Ripple amplitude:                                   ', amp_ripple
     PRINT *, '		            - Ripple coil number:                                 ', nbCoils_ripple
     PRINT *, '		            - triangularity:                                      ', triang
     PRINT *, '		            - ellipticity:                                        ', ellip
     PRINT *, '        ***************** Time stepping ************************'
     PRINT *, '                - dt0:                                                ', time%dt0
     PRINT *, '                - dt modification:                                    ', time%tsw
     PRINT *, '                - time mode:                                          ', TRIM(time%mode)
     PRINT *, '                - legacy stopping rules:                              ', time%legacy_input
     PRINT *, '                - time input units:                                   ', TRIM(time%units)
     PRINT *, '                - start time (solver units):                          ', time%t_start
     PRINT *, '                - Newton initial-guess predictor:                     ', time%newton_predictor
     IF (time%newton_predictor) PRINT *, '                - Predictor relative rate-change limit:               ', time%newton_predictor_rate_limit
     PRINT *, '                - final time (solver units):                          ', time%t_final
     IF (time%dt_reduce_on_failure) THEN
        PRINT *, '                - minimum retry dt (solver units):                    ', time%dt_min
     ENDIF
     IF (time%dt_grow_on_easy) THEN
        PRINT *, '                - maximum dt (solver units):                          ', time%dt_max
        PRINT *, '                - timestep growth factor:                             ', time%dt_growth_factor
        PRINT *, '                - consecutive easy steps for growth:                  ', time%dt_growth_easy_steps
     ENDIF
     PRINT *, '                - max number of time steps:                           ', time%nts
     PRINT *, '                - time integration scheme:                            ', time%tis
     PRINT *, '        ***************** Physics *****************************'
     PRINT *, '                - perp. diffusion in the continuity equation:         ', phys%diff_n
     PRINT *, '                - perp. diffusion in the momentum equation:           ', phys%diff_u
#ifdef TEMPERATURE
     PRINT *, '                - perp. diffusion in the ions energy equation:        ', phys%diff_e
     PRINT *, '                - perp. diffusion in the electrons energy equation:   ', phys%diff_ee
     PRINT *, '                - paral. diffusion for ions temperature:              ', phys%diff_pari
     PRINT *, '                - paral. diffusion for electrons temperature:         ', phys%diff_pare
     PRINT *, '                - temperature exchange coefficient ions/electrons:    ', phys%tie
     PRINT *, '                - temperature diffusion exponential:                  ', phys%epn
     PRINT *, '                - reference Mach number:                              ', phys%Mref
     PRINT *, '                - gamma for Bohm boundary condition on ions:          ', phys%Gmbohm
     PRINT *, '                - gamma for Bohm boundary condition for electrons:    ', phys%Gmbohme
     PRINT *, '                - ionization ion-energy fraction R_E:                 ', &
          &phys%ionization_ion_energy_fraction
     IF(switch%ohmicsrc) THEN
       PRINT *, '             - Zeff                                                ', phys%Zeff
       PRINT *, '             - Ohmic heating                                       ', phys%Pohmic
     ENDIF
#endif
#ifdef VORTICITY
     PRINT *, '                - perp. diffusion in the vorticity equation:          ', phys%diff_vort
     PRINT *, '                - perp. diffusion in the potential equation:          ', phys%diff_pot
#endif
#ifdef NEUTRAL
     PRINT *, '                - diffusion in the neutral equation:                  ', phys%diff_nn
     PRINT *, '                - minimum diffusion in the neutral equation:          ', phys%diff_nn_min
     PRINT *, '                - neutral-pressure continuation:                       ', numer%neutralp_lambda
     PRINT *, '                - neutral-pressure Ti suppression:                     ', phys%neutralp_ti_supp
     PRINT *, '                - neutral flux limiter mode:                           ', &
          TRIM(phys%neutral_flux_limiter_mode)
     PRINT *, '                - neutral flux limiter nodal diagnostics:               ', &
          switch%neutral_flux_limiter_save_diagnostics
     PRINT *, '                - balance diagnostics mode:                            ', &
          TRIM(balance_diagnostics_mode_name(balance_diagnostics_mode_id))
     PRINT *, '                - neutral flux limiter Tn source:                      ', &
          TRIM(phys%neutral_flux_limiter_tn_source)
     PRINT *, '                - neutral flux limiter Tn:                             ', phys%neutral_flux_limiter_tn
     PRINT *, '                - neutral flux limiter epsilon:                        ', phys%neutral_flux_limiter_eps
     PRINT *, '                - neutral flux limiter free-streaming fraction:        ', &
          phys%neutral_flux_limiter_fs_fraction
     PRINT *, '                - neutral flux limiter minimum free-streaming flux:    ', &
          phys%neutral_flux_limiter_fs_flux_min
     PRINT *, '                - recycling coefficient in the neutral equation:      ', phys%Re
     PRINT *, '                - recycling coefficient pump in the neutral equation: ', phys%Re_pump
     PRINT *, '                - neutral atomic recycling coefficient:               ', phys%Re_n
     PRINT *, '                - neutral atomic recycling coefficient at pump:       ', phys%Re_n_pump
     PRINT *, '                - always include Bohm momentum diffusion:             ', phys%bohm_momentum_always_include_diffusion
     PRINT *, '                - recycle plasma diffusion at Bohm walls:             ', phys%recycle_plasma_diffusion
     PRINT *, '                - applying trim:                                      ', phys%apply_trim
     PRINT *, '                - puff coefficient in the neutral equation:           ', phys%puff
     PRINT *, '                - cryopump power coefficient in the neutral equation: ', phys%cryopump_power
     PRINT *, '                - core heat-conduction mode:                          ', TRIM(phys%core_heat_conduction_mode)
     PRINT *, '                - open-field heat-flux saturation:                     ', switch%flux_limiter
     IF (switch%flux_limiter) THEN
       PRINT *, '                - c_fli (ions):                                      ', phys%c_fli
       PRINT *, '                - c_fle (electrons):                                 ', phys%c_fle
     ENDIF
     PRINT *, '                - ion conductivity ceiling [eV]:                     ', phys%T_fluxlim_maxi
     PRINT *, '                - electron conductivity ceiling [eV]:                ', phys%T_fluxlim_maxe
     IF (switch%impurity_radiation) THEN
        PRINT *, '                - impurity model path:                               ', TRIM(ADJUSTL(input%impurity_model_path))
        PRINT *, '                - number of impurity entries:                        ', phys%n_impurities
        DO i = 1, phys%n_impurities
           PRINT *, '                  impurity entry ', i, ': ', TRIM(phys%impurity_names(i)), phys%impurity_concentrations(i)
        END DO
     END IF
     PRINT *, '                - import 1D diffusion profile:                       ', switch%import_diffusion_1D
     PRINT *, '                - perpendicular neutral diffusion:                   ', switch%neutral_perpendicular_diffusion
     PRINT *, '                - neutral wall sources in element volumes:           ', switch%neutral_wall_sources_in_elements
     IF (switch%ME) THEN
        PRINT *, '                - I_0 for moving equilibrium:                         ', phys%I_0
          IF (switch%target_variable /= 0) THEN
             PRINT *, '             - feedback_propotional_gain:                               ', phys%feedback_propotional_gain
             PRINT *, '             - feedback_integral_gain:                                  ', phys%feedback_integral_gain
             PRINT *, '             - feedback_derivative_gain:                                 ', phys%feedback_derivative_gain
             IF (switch%target_variable == 3) THEN
                PRINT *, '             - feedback_propotional_gain_xpr:                            ', phys%feedback_propotional_gain_xpr
                PRINT *, '             - feedback_integral_gain_xpr:                               ', phys%feedback_integral_gain_xpr
                PRINT *, '             - feedback_derivative_gain_xpr:                              ', phys%feedback_derivative_gain_xpr
             ENDIF
          ENDIF
     ENDIF
#endif
#ifdef KEQUATION
     PRINT *, '                - minimum perp diffusion in the k equation:           ', phys%diff_k_min
     PRINT *, '                - maximum perp diffusion in the k equation:           ', phys%diff_k_max
     PRINT *, '                - maximum k:                                          ', phys%k_max
#endif
     PRINT *, '                - constant for the momentum equation (isoth)          ', phys%a
     PRINT *, '                - diagonal implicit sources                           ', phys%diagsource
     PRINT *, '        ***************** Switches ****************************'
     PRINT *, '                - stady state simulation:                             ', switch%steady
     PRINT *, '                - axisym:                                             ', switch%axisym
     IF (switch%init.EQ.1) THEN
        PRINT *, '  Initializing with analytical solution at nodes                    '
     ELSE
        PRINT *, '  Initializing with L2 projection                                   '
     ENDIF
     PRINT *, '                - driftdia:                                           ', driftdia
     PRINT *, '                - driftexb:                                           ', driftexb
     PRINT *, '                - test case:                                          ', testcase
     PRINT *, '                - Ohmic heating:                                      ', OhmicSrc
     PRINT *, '                - Moving equilibrium:                                 ', ME
     PRINT *, '                - Diffusion adjusted to plasma current:               ', diff_reverse_Ip
     PRINT *, '                - RMP:                                                ', RMP
     PRINT *, '                - Ripple:                                             ', Ripple
     PRINT *, '                - shockcp:                                            ', shockcp
     PRINT *, '                - logrho:                                             ', logrho
     PRINT *, '                - thresh:                                             ', thresh
     PRINT *, '                - filter:                                             ', filter
     PRINT *, '                - ckeramp:                                            ', ckeramp
     PRINT *, '                - saveNR:                                             ', saveNR
     PRINT *, '                - saveNR_debug:                                       ', saveNR_debug
     PRINT *, '                - transport_1d:                          ', transport_1d
     PRINT *, '                - transport_model_path:                  ', TRIM(ADJUSTL(input%transport_model_path))
     PRINT *, '                - transport_model:                       ', TRIM(transport_model_input%transport_model)
     PRINT *, '                - rho_core (transport model):            ', transport_model_input%rho_core
     PRINT *, '                - rho_edge (transport model):            ', transport_model_input%rho_edge
     PRINT *, '                - rho_diffusion_model_max (transport model):       ', transport_model_input%rho_diffusion_model_max
     PRINT *, '                - transport_region_policy (transport model):       ', &
          TRIM(transport_model_input%transport_region_policy)
     PRINT *, '                - c_bohm_i (transport model):           ', transport_model_input%c_bohm_i
     PRINT *, '                - c_gyrobohm_i (transport model):       ', transport_model_input%c_gyrobohm_i
     PRINT *, '                - c_bohm_e (transport model):           ', transport_model_input%c_bohm_e
     PRINT *, '                - c_gyrobohm_e (transport model):       ', transport_model_input%c_gyrobohm_e
     PRINT *, '                - c_bohm_n (transport model):           ', transport_model_input%c_bohm_n
     PRINT *, '                - c_bohm_n_rho_slope (transport model): ', &
          transport_model_input%c_bohm_n_rho_slope
     PRINT *, '                - prandtl (transport model):            ', transport_model_input%prandtl
     PRINT *, '                - pinch_model (transport model):        ', transport_model_input%pinch_model
     PRINT *, '                - transport_1d_relaxation (transport model): ', transport_model_input%transport_1d_relaxation
     PRINT *, '                - pinch_equations (transport model):    ', transport_model_input%pinch_equations
     PRINT *, '                - c_pinch (transport model):            ', transport_model_input%c_pinch
     PRINT *, '                - nu_th (transport model):              ', transport_model_input%nu_th
     PRINT *, '        ***************** Numerics ****************************'
#ifdef TEMPERATURE
     SELECT CASE (numer%stab)
     CASE (stab_prescribed)
        PRINT *, '                - stabilization: 1 (prescribed diagonal tau)'
     CASE (stab_automatic)
        PRINT *, '                - stabilization: 2 (automatic diagonal tau)'
     END SELECT
#else
     PRINT *, '                - stabilization type:                                 ', numer%stab
#endif
     PRINT *, '                - tau(1):                                             ', numer%tau(1)
     PRINT *, '                - tau(2):                                             ', numer%tau(2)
     PRINT *, '                - tau(3):                                             ', numer%tau(3)
     PRINT *, '                - tau(4):                                             ', numer%tau(4)
     PRINT *, '                - tau(5):                                             ', numer%tau(5)
     PRINT *, '                - tau(6):                                             ', numer%tau(6)
     PRINT *, '                - tau(7):                                             ', numer%tau(7)
     PRINT *, '                - max number of N-R iterations:                       ', numer%nrp
     PRINT *, '                - tolerance for the N-R scheme:                       ', numer%tNR
     PRINT *, '                - require nonnegative raw neutral density:           ', numer%check_neutral_positivity
     PRINT *, '                - Newton formulation:                                ', TRIM(numer%newton_formulation)
     PRINT *, '                - tolerance for the steady state achievement:         ', numer%tTM
     IF (switch%shockcp .GT. 0) THEN
        PRINT *, '                - shock capturing coeff:                            ', numer%sc_coe
        PRINT *, '                - shock capturing sensibility:                      ', numer%sc_sen
     END IF
     IF (switch%difcor .GT. 0) THEN
        PRINT *, '                - adding diffusion in corners, in position:         ', switch%difcor
        PRINT *, '                - diffusion coefficient in corners:                 ', numer%dc_coe
     END IF
     IF (switch%thresh .GT. 0) THEN
        PRINT *, '                - using a threshold at rho:                         ', numer%thr
        PRINT *, '                - using a threshold at pressure:                    ', numer%thrpre
     END IF
     PRINT *, '                - using a dumping factor for Newton-Raphson:          ', numer%dumpnr
#ifdef TOR3D
     PRINT *, '                - number of elements in the toroidal direction:       ', numer%ntor
     PRINT *, '                - polynomial degree in the toroidal direction:        ', numer%ptor
#ifdef PARALL
     PRINT *, '                - number of MPI partitions in the toroidal direction :', numer%npartor
#endif
     PRINT *, '                - max extention in the toroidal direction:            ', numer%tmax
#endif
     PRINT *, '                - dumping for ExB term:       ', numer%exbdump
     IF(adapt%adaptivity) THEN
        PRINT *, '        ***************** Adaptivity ****************************'
        PRINT *, '                - adaptivity :                                         ', adapt%adaptivity
        PRINT *, '                - maximum global adaptive elements (0 = unlimited):    ', adapt%max_elements
        PRINT *, '                - projection recovery gap / shortest old edge:         ', &
             adapt%projection_recovery_distance_ratio
        PRINT *, '                - adaptivity evaluator:                                ', adapt%evaluator
        PRINT *, '                - option for shock capturing:                          ', adapt%shockcp_adapt
        PRINT *, '                - threshold for the indicator:                         ', adapt%thr_ind
        PRINT *, '                - tollerance estimator:                                ', adapt%tol_est
        PRINT *, '                - parameter for estimator:                             ', adapt%param_est
        PRINT *, '                - adaptivity in time:                                  ', adapt%time_adapt
        PRINT *, '                - adaptivity in NR:                                    ', adapt%NR_adapt
        PRINT *, '                - frequence of time adaptivity:                        ', adapt%freq_t_adapt
        PRINT *, '                - frequence of NR adaptivity:                          ', adapt%freq_NR_adapt
        PRINT *, '                - NR divergence adaptivity:                            ', adapt%div_adapt
        PRINT *, '                - maximum divergence refinements per timestep:         ', adapt%max_divergence_refinements
        PRINT *, '                - restart adaptivity:                                  ', adapt%rest_adapt
        PRINT *, '                - oscillations on the solution adaptivity:             ', adapt%osc_adapt
        PRINT *, '                - maximum oscillation refinements per timestep:        ', adapt%max_oscillation_refinements
        PRINT *, '                - oscillations tollerance adaptivity:                  ', adapt%osc_tol
        PRINT *, '                - threshold oscillations for saving checkpoint:        ', adapt%osc_check

        IF(adapt%difference .EQ. 0) THEN
           PRINT *, '                - difference type for the estimator:              ', 'relative'
        ELSE
           PRINT *, '                - difference type for the estimator:              ', 'absolute'
        ENDIF
     ENDIF
     PRINT *, '        ***************** Linear solver params******************'
     IF (lssolver%sollib == 1) THEN
        PRINT *, '                - Library used for the linear system:   PASTIX      '
     ELSEIF (lssolver%sollib == 2) THEN
        PRINT *, '                - Library used for the linear system:   PSBLAS      '
        PRINT *, '                - Iterative method:                                 ', lssolver%kmethd
        PRINT *, '                - Preconditioner:                                   ', lssolver%ptype
        PRINT *, '                - Stopping criterion type                           ', lssolver%istop
        PRINT *, '                - Stopping criterion tolerance                      ', lssolver%tol
        PRINT *, '                - Restart:                                          ', lssolver%rest
     ELSEIF (lssolver%sollib == 3) THEN
        PRINT *, '                - Library used for the linear system:   PETSc      '
        PRINT *, '                - COO matrix assembly:                              ', lssolver%coo_assembly
        PRINT *, '                - Iterative method:                                 ', lssolver%kspmethd
        PRINT *, '                - Preconditioner:                                   ', lssolver%pctype
        IF (LEN_TRIM(lssolver%petsc_factor_solver) > 0) THEN
           PRINT *, '                - LU factorization backend:                         ', TRIM(lssolver%petsc_factor_solver)
        ENDIF
        PRINT *, '                - Relative tollerance                               ', lssolver%rtol
        PRINT *, '                - Absolute tollerance                               ', lssolver%atol
        PRINT *, '                - Max number of iteration:                          ', lssolver%kspitmax
        PRINT *, '                - Set to zero the initial guess                     ', lssolver%igz
        PRINT *, '                - Recompute preconditioner at each NR               ', lssolver%rprecond
        PRINT *, '                - Norm type                                         ', lssolver%kspnorm
        PRINT *, '                - Gmres restart value                               ', lssolver%gmresres
        PRINT *, '                - Display convergence at each iteration             ', lssolver%kspitrace
        PRINT *, '                - MultiGrid (MG) levels                             ', lssolver%mglevels
        PRINT *, '                - MultiGrid (MG) cycle type                         ', lssolver%mgcycletype
        PRINT *, '                - MultiGrid (MG) type form                          ', lssolver%mgtypeform
     ENDIF

     PRINT *, '        '
  END IF

CONTAINS

#include "namelist_defaults.inc"

  SUBROUTINE configure_time_input()
    SELECT CASE (time_mode)
    CASE ('legacy', 'fixed', 'prescribed', 'adaptive')
    CASE DEFAULT
       CALL invalid_time_input('time_mode must be legacy, fixed, prescribed or adaptive')
    END SELECT
    SELECT CASE (time_units)
    CASE ('normalized', 'seconds')
    CASE DEFAULT
       CALL invalid_time_input('time_units must be normalized or seconds')
    END SELECT
    IF ((time_mode == 'legacy' .OR. adaptive_continuation) .AND. t_final /= time_input_unset) &
         CALL invalid_time_input('t_final requires an explicit physical time_mode')

    IF (.NOT. ieee_is_finite(t_start)) CALL invalid_time_input('t_start must be finite')
    IF (.NOT. ieee_is_finite(dt0)) CALL invalid_time_input('dt0 must be finite')
    IF (tfi /= time_input_unset) THEN
       IF (.NOT. ieee_is_finite(tfi)) CALL invalid_time_input('tfi must be finite')
       IF (t_final /= time_input_unset .AND. t_final /= tfi) &
            CALL invalid_time_input('tfi and t_final specify different final times')
       t_final = tfi
       IF (MPIvar%glob_id == 0) WRITE(6,*) 'WARNING: tfi is deprecated; use t_final in physical time modes.'
    ENDIF

    IF (time_mode == 'legacy') THEN
       IF (psdtime .AND. (dt_reduce_on_failure .OR. dt_grow_on_easy .OR. newton_predictor)) &
            CALL invalid_time_input("Set time_mode='adaptive' in TIME_LST to use timestep adaptation or Newton prediction with psdtime=true")
       IF (newton_predictor) CALL invalid_time_input('Newton predictor requires an explicit physical time_mode')
       IF (t_start /= 0.d0) CALL invalid_time_input('t_start requires an explicit physical time_mode')
       IF (dt_reduce_on_failure .OR. dt_grow_on_easy) &
            CALL invalid_time_input('Timestep adaptation requires an explicit physical time_mode')
       IF (t_final == time_input_unset) t_final = 0.d0
       IF (MPIvar%glob_id == 0) WRITE(6,*) &
            'WARNING: legacy time stepping retains nts-based stopping; tfi is not enforced.'
       RETURN
    ENDIF

    IF (adaptive_continuation) THEN
       IF (steady .OR. ME) &
            CALL invalid_time_input('Adaptive diffusion continuation requires steady=false and ME=false')
       IF (nts < 1 .OR. t_start /= 0.d0) &
            CALL invalid_time_input('Adaptive diffusion continuation requires positive nts and zero t_start')
       IF (.NOT.ieee_is_finite(diffred)) &
            CALL invalid_time_input('Adaptive diffusion continuation requires a representable fractional reduction (0 < diffred < 1)')
       IF (diffred <= 0.d0 .OR. diffred >= 1.d0 .OR. 1.d0-diffred == 1.d0) &
            CALL invalid_time_input('Adaptive diffusion continuation requires a representable fractional reduction (0 < diffred < 1)')
       IF (.NOT.ieee_is_finite(diffred_min_decrement)) &
            CALL invalid_time_input('diffred_min_decrement must be positive and at most 1-diffred')
       IF (diffred_min_decrement == time_input_unset) diffred_min_decrement = MIN(0.01d0,1.d0-diffred)
       IF (1.d0-diffred_min_decrement >= 1.d0 .OR. &
            diffred+diffred_min_decrement > 1.d0) &
            CALL invalid_time_input('diffred_min_decrement must be positive and at most 1-diffred')
       ! Permit equivalent decimal inputs such as diffred=0.8 and decrement=0.2.
       diffred_min_decrement = MIN(diffred_min_decrement,1.d0-diffred)
       dt_reduce_on_failure = .TRUE.
       IF (t_final == time_input_unset) t_final = 0.d0
    ELSE
       IF (steady .OR. psdtime) CALL invalid_time_input('Physical time_mode requires steady=false and psdtime=false')
       IF (t_final == time_input_unset) CALL invalid_time_input('Physical time_mode requires t_final')
       IF (.NOT. ieee_is_finite(t_final)) CALL invalid_time_input('t_final must be finite')
       IF (t_final <= t_start) CALL invalid_time_input('t_final must be greater than t_start')
    ENDIF
    IF (time_mode == 'prescribed') THEN
       IF (dt_grow_on_easy) CALL invalid_time_input('Prescribed time_mode does not support timestep growth')
    ELSE
       IF (dt0 <= 0.d0) CALL invalid_time_input('Fixed/adaptive time_mode requires positive dt0')
    ENDIF
    IF (time_mode == 'fixed' .AND. (dt_reduce_on_failure .OR. dt_grow_on_easy)) &
         CALL invalid_time_input('Fixed time_mode does not support timestep adaptation')
    IF (tis /= 1) CALL invalid_time_input('Physical time modes currently require BDF1 (tis=1), as does adaptive diffusion continuation')
    IF (newton_predictor) THEN
       IF (.NOT. ieee_is_finite(newton_predictor_rate_limit)) &
            CALL invalid_time_input('Newton predictor rate limit must be finite and nonnegative')
       IF (newton_predictor_rate_limit < 0.d0) &
            CALL invalid_time_input('Newton predictor rate limit must be finite and nonnegative')
    ENDIF
    IF (.NOT. ieee_is_finite(dt_min) .OR. dt_min < 0.d0) &
         CALL invalid_time_input('dt_min must be finite and nonnegative')
    IF (dt_reduce_on_failure .AND. dt_min <= 0.d0) &
         CALL invalid_time_input('Timestep reduction requires positive dt_min')
    IF (time_mode == 'adaptive' .AND. dt0 < dt_min) &
         CALL invalid_time_input('Adaptive dt0 must not be smaller than dt_min')
    IF (.NOT. ieee_is_finite(dt_max) .OR. dt_max < 0.d0) &
         CALL invalid_time_input('dt_max must be finite and nonnegative')
    IF (dt_max > 0.d0 .AND. dt_max < MAX(dt0,dt_min)) &
         CALL invalid_time_input('dt_max must not be smaller than dt0 or dt_min')
    IF (dt_grow_on_easy) THEN
       IF (dt_max <= 0.d0) CALL invalid_time_input('Timestep growth requires positive dt_max')
       IF (.NOT. ieee_is_finite(dt_growth_factor) .OR. dt_growth_factor <= 1.d0) &
            CALL invalid_time_input('dt_growth_factor must be finite and greater than one')
       IF (dt_growth_easy_steps < 1) CALL invalid_time_input('Growth easy-step count must be positive')
    ENDIF
  END SUBROUTINE configure_time_input

  SUBROUTINE invalid_time_input(message)
    CHARACTER(LEN=*), INTENT(IN) :: message
    IF (MPIvar%glob_id == 0) WRITE(6,*) 'Invalid time input: ', message
    STOP 1
  END SUBROUTINE invalid_time_input

END SUBROUTINE READ_input

SUBROUTINE read_optional_groups(unit, bcflags)
  USE globals, ONLY: phys, input, bc_dirichlet_weak_form, Prescribed_state, Gaussian_source
  USE MPI_OMP, ONLY: MPIvar
  USE solver_status, ONLY: finite_solver_values
  INTEGER, INTENT(IN) :: unit, bcflags(:)
  REAL*8, PARAMETER :: unset = -HUGE(0.d0)
  REAL*8 :: density, parallel_velocity, ion_temperature, electron_temperature
  REAL*8 :: neutral_density, neutral_parallel_flux, k, flux_gaussian_width
  INTEGER :: i, ios, boundary_tag
  CHARACTER(1024) :: line
  CHARACTER(32) :: group_name
  CHARACTER(256) :: message
  NAMELIST /INITIAL_STATE_LST/ density, parallel_velocity, ion_temperature, electron_temperature, &
       neutral_density, neutral_parallel_flux, k, flux_gaussian_width
  NAMELIST /BOUNDARY_STATE_LST/ boundary_tag, density, parallel_velocity, ion_temperature, electron_temperature, &
       neutral_density, neutral_parallel_flux, k

  phys%initial_state = Prescribed_state()
  phys%initial_flux_gaussian_width = 0.d0
  phys%weak_boundary_state = Prescribed_state()
  IF (ALLOCATED(input%gaussian_sources)) DEALLOCATE(input%gaussian_sources)
  ! Locate optional groups independently of the required namelist order.
  ! Reading the header first distinguishes a missing group from a truncated one.
  REWIND (unit)
  DO
     READ (unit, '(A)', IOSTAT=ios, IOMSG=message) line
     IF (IS_IOSTAT_END(ios)) EXIT
     IF (ios /= 0) CALL state_input_error('param.txt', message)
     i = VERIFY(line, ' '//ACHAR(9))
     IF (i == 0) CYCLE
     IF (line(i:i) /= '&' .AND. line(i:i) /= '$') CYCLE
     line = line(i+1:)
     i = SCAN(line, ' /!'//ACHAR(9))
     IF (i == 0) CYCLE
     group_name = line(:i-1)
     DO i = 1, LEN_TRIM(group_name)
        ios = IACHAR(group_name(i:i))
        IF (ios >= IACHAR('a') .AND. ios <= IACHAR('z')) group_name(i:i) = ACHAR(ios - 32)
     END DO
     density = unset
     parallel_velocity = unset
     ion_temperature = unset
     electron_temperature = unset
     neutral_density = unset
     neutral_parallel_flux = unset
     k = unset
     SELECT CASE (group_name)
     CASE ('GAUSSIAN_SOURCE_LST')
        BACKSPACE (unit)
        CALL read_gaussian_source()
     CASE ('INITIAL_STATE_LST')
        IF (phys%initial_state%active) CALL state_input_error(group_name, 'duplicate group')
        flux_gaussian_width = 0.d0
        BACKSPACE (unit)
        READ (unit, NML=INITIAL_STATE_LST, IOSTAT=ios, IOMSG=message)
        IF (ios /= 0) CALL state_input_error(group_name, message)
        IF (.NOT. finite_solver_values([flux_gaussian_width])) &
             CALL state_input_error(group_name, 'flux_gaussian_width must be finite')
        IF (flux_gaussian_width < 0.d0) &
             CALL state_input_error(group_name, 'flux_gaussian_width must be nonnegative')
        phys%initial_flux_gaussian_width = flux_gaussian_width
        CALL set_prescribed_state(phys%initial_state)
     CASE ('BOUNDARY_STATE_LST')
        boundary_tag = 0
        BACKSPACE (unit)
        READ (unit, NML=BOUNDARY_STATE_LST, IOSTAT=ios, IOMSG=message)
        IF (ios /= 0) CALL state_input_error(group_name, message)
        IF (boundary_tag < 1 .OR. boundary_tag > SIZE(bcflags)) &
             CALL state_input_error(group_name, 'boundary_tag must index bcflags')
        IF (bcflags(boundary_tag) /= bc_dirichlet_weak_form) &
             CALL state_input_error(group_name, 'boundary_tag must select a weak Dirichlet boundary (bcflags = 2)')
        IF (phys%weak_boundary_state(boundary_tag)%active) &
             CALL state_input_error(group_name, 'duplicate boundary_tag')
        CALL set_prescribed_state(phys%weak_boundary_state(boundary_tag))
     END SELECT
  END DO

CONTAINS

  SUBROUTINE read_gaussian_source()
    REAL*8 :: dr, dz, sigmar, sigmaz, particle_rate, parallel_force, ion_power, electron_power
    REAL*8 :: neutral_particle_rate, neutral_parallel_force, r_center, z_center
    TYPE(Gaussian_source) :: source
    NAMELIST /GAUSSIAN_SOURCE_LST/ dr, dz, r_center, z_center, sigmar, sigmaz, particle_rate, parallel_force, &
         ion_power, electron_power, neutral_particle_rate, neutral_parallel_force

    dr = unset
    dz = unset
    r_center = unset
    z_center = unset
    sigmar = 0.d0
    sigmaz = 0.d0
    particle_rate = 0.d0
    parallel_force = 0.d0
    ion_power = 0.d0
    electron_power = 0.d0
    neutral_particle_rate = 0.d0
    neutral_parallel_force = 0.d0
    READ (unit, NML=GAUSSIAN_SOURCE_LST, IOSTAT=ios, IOMSG=message)
    IF (ios /= 0) CALL state_input_error(group_name, message)
    IF (.NOT. finite_solver_values([dr,dz,r_center,z_center,sigmar,sigmaz,particle_rate,parallel_force,ion_power, &
         electron_power,neutral_particle_rate,neutral_parallel_force])) &
         CALL state_input_error(group_name, 'all source parameters must be finite')
    IF (MIN(particle_rate,neutral_particle_rate,ion_power,electron_power) < 0.d0) &
         CALL state_input_error(group_name, 'particle rates and powers must be nonnegative')
    IF (ALL([particle_rate,parallel_force,ion_power,electron_power,neutral_particle_rate, &
         neutral_parallel_force] == 0.d0)) RETURN
    IF (r_center /= unset .OR. z_center /= unset) THEN
       IF (r_center == unset .OR. z_center == unset) &
            CALL state_input_error(group_name, 'specify both r_center and z_center [m]')
       IF (dr /= unset .OR. dz /= unset) &
            CALL state_input_error(group_name, 'use either r_center and z_center or dr and dz')
       IF (r_center <= 0.d0) CALL state_input_error(group_name, 'positive r_center required [m]')
    ELSE
       r_center = 0.d0
       z_center = 0.d0
    ENDIF
    IF (dr == unset) dr = 0.d0
    IF (dz == unset) dz = 0.d0
    IF (MIN(sigmar,sigmaz) <= 0.d0) CALL state_input_error(group_name, 'positive sigmar and sigmaz required [m]')
#ifndef NGAMMA
    CALL state_input_error(group_name, 'requires plasma equations')
#endif
#ifndef TEMPERATURE
    IF (ion_power /= 0.d0 .OR. electron_power /= 0.d0) &
         CALL state_input_error(group_name, 'ion_power and electron_power require energy equations')
#endif
#ifndef NEUTRAL
    IF (neutral_particle_rate /= 0.d0) CALL state_input_error(group_name, 'neutral_particle_rate requires neutral density')
#endif
#ifndef NEUTRALGAMMA
    IF (neutral_parallel_force /= 0.d0) CALL state_input_error(group_name, 'neutral_parallel_force requires neutral momentum')
#endif
    source = Gaussian_source(dr=dr, dz=dz, r_center=r_center, z_center=z_center, sigmar=sigmar, sigmaz=sigmaz, &
         particle_rate=particle_rate, parallel_force=parallel_force, ion_power=ion_power, electron_power=electron_power, &
         neutral_particle_rate=neutral_particle_rate, neutral_parallel_force=neutral_parallel_force)
    IF (.NOT. ALLOCATED(input%gaussian_sources)) ALLOCATE(input%gaussian_sources(0))
    input%gaussian_sources = [input%gaussian_sources,source]
  END SUBROUTINE read_gaussian_source

  SUBROUTINE set_prescribed_state(state)
    TYPE(Prescribed_state), INTENT(OUT) :: state

    IF (.NOT. finite_solver_values([density, parallel_velocity, ion_temperature, electron_temperature, &
                                    neutral_density, neutral_parallel_flux, k])) &
         CALL state_input_error(group_name, 'state values must be finite')
    IF (density /= unset .AND. density <= 0.d0) CALL state_input_error(group_name, 'density must be positive [m^-3]')
    IF (ion_temperature /= unset .AND. ion_temperature <= 0.d0) &
         CALL state_input_error(group_name, 'ion_temperature must be positive [eV]')
    IF (electron_temperature /= unset .AND. electron_temperature <= 0.d0) &
         CALL state_input_error(group_name, 'electron_temperature must be positive [eV]')
#ifndef TEMPERATURE
    IF (ion_temperature /= unset .OR. electron_temperature /= unset) &
         CALL state_input_error(group_name, 'ion_temperature and electron_temperature require a thermal model')
#endif
#ifdef NEUTRAL
    IF (neutral_density /= unset .AND. neutral_density < 0.d0) &
         CALL state_input_error(group_name, 'neutral_density must be nonnegative [m^-3]')
#else
    IF (neutral_density /= unset) CALL state_input_error(group_name, 'neutral_density requires a neutral density equation')
#endif
#ifdef NEUTRALGAMMA
    IF (neutral_density == 0.d0) &
         CALL state_input_error(group_name, 'neutral_density must be positive with a neutral momentum equation')
#else
    IF (neutral_parallel_flux /= unset) &
         CALL state_input_error(group_name, 'neutral_parallel_flux requires a neutral momentum equation')
#endif
#ifdef KEQUATION
    IF (k /= unset .AND. k < 0.d0) CALL state_input_error(group_name, 'k must be nonnegative [m^2/s^2]')
#else
    IF (k /= unset) CALL state_input_error(group_name, 'k requires a turbulent energy equation')
#endif
    state%active = .TRUE.
    IF (density /= unset) state%density = density
    IF (parallel_velocity /= unset) state%parallel_velocity = parallel_velocity
    IF (ion_temperature /= unset) state%ion_temperature = ion_temperature
    IF (electron_temperature /= unset) state%electron_temperature = electron_temperature
    IF (neutral_density /= unset) state%neutral_density = neutral_density
    IF (neutral_parallel_flux /= unset) state%neutral_parallel_flux = neutral_parallel_flux
    IF (k /= unset) state%k = k
  END SUBROUTINE set_prescribed_state

  SUBROUTINE state_input_error(group, detail)
    CHARACTER(LEN=*), INTENT(IN) :: group, detail
    IF (MPIvar%glob_id == 0) WRITE (6, '(3A)') TRIM(group), ' - ', TRIM(detail)
    STOP 1
  END SUBROUTINE state_input_error
END SUBROUTINE read_optional_groups

SUBROUTINE read_transport_model_input()
  USE transport_models_1d_config, ONLY: tm1d_validate_relaxation, transport_model_config_t, tm1d_config_apply
  USE globals
  USE MPI_OMP
  IMPLICIT NONE

  REAL*8 :: transport_1d_relaxation
  INTEGER :: utransport, ios
  REAL*8 :: rho_core, rho_edge, rho_diffusion_model_max, c_bohm_i, c_gyrobohm_i, c_bohm_e, c_gyrobohm_e, c_bohm_n, c_bohm_n_rho_slope, prandtl, c_pinch, nu_th, vpinch_const_phys, rho_pinch_axis_width, rho_pinch_model_max, rho_pinch_edge_width, rho_blend_width, diff_n_min_phys, diff_u_min_phys, diff_e_min_phys, diff_ee_min_phys
  INTEGER :: pinch_model, pinch_equations(4)
  INTEGER :: band_equations(4)
  CHARACTER(LEN=32) :: diffusion_coordinate
  REAL*8 :: band_diff_phys(4), band_center, band_width, band_transition_width
  REAL*8 :: far_sol_min_phys(4), far_sol_start, far_sol_width, far_sol_pfr_scale
  TYPE(transport_model_config_t) :: checked_config
  CHARACTER(LEN=32) :: transport_region_policy
  CHARACTER(LEN=32) :: transport_model, profile_operation
  CHARACTER(LEN=1000) :: profile_path
  NAMELIST /TRANSPORT_MODEL_1D_LST/ transport_model, profile_path, profile_operation, &
       transport_1d_relaxation, rho_core, rho_edge, rho_diffusion_model_max, &
       transport_region_policy, c_bohm_i, c_gyrobohm_i, c_bohm_e, c_gyrobohm_e, &
       c_bohm_n, c_bohm_n_rho_slope, prandtl, pinch_model, pinch_equations, c_pinch, nu_th, &
       vpinch_const_phys, &
       rho_pinch_axis_width, rho_pinch_model_max, rho_pinch_edge_width, &
       rho_blend_width, diff_n_min_phys, diff_u_min_phys, diff_e_min_phys, &
       diff_ee_min_phys, band_equations, band_diff_phys, band_center, band_width, band_transition_width, &
       diffusion_coordinate, far_sol_min_phys, far_sol_start, far_sol_width, far_sol_pfr_scale

  transport_model_input = Transport_model_input_type()
  transport_model = transport_model_input%transport_model
  profile_operation = transport_model_input%profile_operation
  profile_path = transport_model_input%profile_path
  transport_1d_relaxation = transport_model_input%transport_1d_relaxation
  band_equations = transport_model_input%band_equations
  diffusion_coordinate = transport_model_input%diffusion_coordinate
  band_diff_phys = transport_model_input%band_diff_phys
  band_center = transport_model_input%band_center
  band_width = transport_model_input%band_width
  band_transition_width = transport_model_input%band_transition_width
  far_sol_min_phys = transport_model_input%far_sol_min_phys
  far_sol_start = transport_model_input%far_sol_start
  far_sol_width = transport_model_input%far_sol_width
  far_sol_pfr_scale = transport_model_input%far_sol_pfr_scale
  rho_core = transport_model_input%rho_core
  rho_edge = transport_model_input%rho_edge
  rho_diffusion_model_max = transport_model_input%rho_diffusion_model_max
  transport_region_policy = transport_model_input%transport_region_policy
  c_bohm_i = transport_model_input%c_bohm_i
  c_gyrobohm_i = transport_model_input%c_gyrobohm_i
  c_bohm_e = transport_model_input%c_bohm_e
  c_gyrobohm_e = transport_model_input%c_gyrobohm_e
  c_bohm_n = transport_model_input%c_bohm_n
  c_bohm_n_rho_slope = transport_model_input%c_bohm_n_rho_slope
  prandtl = transport_model_input%prandtl
  pinch_model = transport_model_input%pinch_model
  pinch_equations = transport_model_input%pinch_equations
  c_pinch = transport_model_input%c_pinch
  nu_th = transport_model_input%nu_th
  vpinch_const_phys = transport_model_input%vpinch_const_phys
  rho_pinch_axis_width = transport_model_input%rho_pinch_axis_width
  rho_pinch_model_max = transport_model_input%rho_pinch_model_max
  rho_pinch_edge_width = transport_model_input%rho_pinch_edge_width
  rho_blend_width = transport_model_input%rho_blend_width
  diff_n_min_phys = transport_model_input%diff_n_min_phys
  diff_u_min_phys = transport_model_input%diff_u_min_phys
  diff_e_min_phys = transport_model_input%diff_e_min_phys
  diff_ee_min_phys = transport_model_input%diff_ee_min_phys

  IF (LEN_TRIM(input%transport_model_path) == 0) RETURN

  utransport = 101
  OPEN(utransport, file=TRIM(ADJUSTL(input%transport_model_path)), status='old', iostat=ios)
  IF (ios /= 0) THEN
     IF (MPIvar%glob_id == 0) WRITE(6,*) 'Warning: could not open transport model settings file: ', TRIM(ADJUSTL(input%transport_model_path))
     RETURN
  END IF

  READ(utransport, nml=TRANSPORT_MODEL_1D_LST, iostat=ios)
  CLOSE(utransport)
  IF (ios /= 0) THEN
     IF (MPIvar%glob_id == 0) WRITE(6,*) 'Error: could not read TRANSPORT_MODEL_1D_LST from file: ', TRIM(ADJUSTL(input%transport_model_path))
     ERROR STOP 'Invalid TRANSPORT_MODEL_1D_LST'
  END IF

  SELECT CASE (transport_model)
  CASE ('bohm_gyrobohm')
     IF (profile_path /= '' .OR. profile_operation /= 'replace') &
          ERROR STOP 'Profile settings require transport_model=prescribed'
  CASE ('prescribed')
     IF (switch%import_diffusion_1D) ERROR STOP 'Cannot combine prescribed transport and import_diffusion_1D'
     IF (profile_path == '') ERROR STOP 'Prescribed transport requires profile_path'
     IF (profile_operation /= 'replace' .AND. profile_operation /= 'add') &
          ERROR STOP 'profile_operation must be replace or add'
     pinch_equations = 0
  CASE DEFAULT
     ERROR STOP 'transport_model must be bohm_gyrobohm or prescribed'
  END SELECT
  transport_model_input%transport_model = transport_model
  transport_model_input%profile_path = ADJUSTL(profile_path)
  transport_model_input%profile_operation = profile_operation

  IF (ANY(pinch_equations < 0) .OR. ANY(pinch_equations > 4)) &
       ERROR STOP 'pinch_equations entries must be in [0,4] (0 means unused)'

  CALL tm1d_validate_relaxation(transport_1d_relaxation)
  ! Validate physical diffusion-shape inputs using the direct configuration contract.
  CALL tm1d_config_apply(checked_config, 1.d0, 1.d0, band_equations=band_equations, &
       band_diff_phys=band_diff_phys, band_center=band_center, band_width=band_width, &
       band_transition_width=band_transition_width, diffusion_coordinate=diffusion_coordinate, &
       far_sol_min_phys=far_sol_min_phys, far_sol_start=far_sol_start, &
       far_sol_width=far_sol_width, far_sol_pfr_scale=far_sol_pfr_scale)
  transport_model_input%band_equations = band_equations
  transport_model_input%diffusion_coordinate = diffusion_coordinate
  transport_model_input%band_diff_phys = band_diff_phys
  transport_model_input%band_center = band_center
  transport_model_input%band_width = band_width
  transport_model_input%band_transition_width = band_transition_width
  transport_model_input%far_sol_min_phys = far_sol_min_phys
  transport_model_input%far_sol_start = far_sol_start
  transport_model_input%far_sol_width = far_sol_width
  transport_model_input%far_sol_pfr_scale = far_sol_pfr_scale
  transport_model_input%transport_1d_relaxation = transport_1d_relaxation
  transport_model_input%rho_core = rho_core
  transport_model_input%rho_edge = rho_edge
  transport_model_input%rho_diffusion_model_max = rho_diffusion_model_max
  transport_model_input%transport_region_policy = TRIM(ADJUSTL(transport_region_policy))
  transport_model_input%c_bohm_i = c_bohm_i
  transport_model_input%c_gyrobohm_i = c_gyrobohm_i
  transport_model_input%c_bohm_e = c_bohm_e
  transport_model_input%c_gyrobohm_e = c_gyrobohm_e
  transport_model_input%c_bohm_n = c_bohm_n
  transport_model_input%c_bohm_n_rho_slope = c_bohm_n_rho_slope
  transport_model_input%prandtl = prandtl
  transport_model_input%pinch_model = pinch_model
  transport_model_input%pinch_equations = pinch_equations
  transport_model_input%c_pinch = c_pinch
  transport_model_input%nu_th = nu_th
  transport_model_input%vpinch_const_phys = vpinch_const_phys
  transport_model_input%rho_pinch_axis_width = rho_pinch_axis_width
  transport_model_input%rho_pinch_model_max = rho_pinch_model_max
  transport_model_input%rho_pinch_edge_width = rho_pinch_edge_width
  transport_model_input%rho_blend_width = rho_blend_width
  transport_model_input%diff_n_min_phys = diff_n_min_phys
  transport_model_input%diff_u_min_phys = diff_u_min_phys
  transport_model_input%diff_e_min_phys = diff_e_min_phys
  transport_model_input%diff_ee_min_phys = diff_ee_min_phys
END SUBROUTINE read_transport_model_input

SUBROUTINE read_impurity_radiation_input()
  USE globals
  USE MPI_OMP
  IMPLICIT NONE

  INTEGER, PARAMETER :: max_impurity_entries = 64
  INTEGER :: uimpurity, ios, i
  INTEGER :: n_impurities, impurity_concentration_dimension
  CHARACTER(LEN=20) :: impurity_names(max_impurity_entries)
  CHARACTER(LEN=1000) :: impurity_concentration_path
  REAL*8 :: impurity_concentrations(max_impurity_entries)
  NAMELIST /IMPURITY_RADIATION_LST/ n_impurities, impurity_names, impurity_concentrations, &
       &impurity_concentration_path, impurity_concentration_dimension

  IF (LEN_TRIM(input%impurity_model_path) == 0) THEN
     IF (MPIvar%glob_id == 0) WRITE(6,*) 'impurity_model_path must be set when impurity_radiation is enabled'
     STOP
  END IF

  n_impurities = 0
  impurity_names = ''
  impurity_concentrations = 0.d0
  impurity_concentration_path = ''
  impurity_concentration_dimension = 0

  uimpurity = 102
  OPEN(uimpurity, file=TRIM(ADJUSTL(input%impurity_model_path)), status='old', iostat=ios)
  IF (ios /= 0) THEN
     IF (MPIvar%glob_id == 0) WRITE(6,*) 'Could not open impurity radiation settings file: ', &
          &TRIM(ADJUSTL(input%impurity_model_path))
     STOP
  END IF

  READ(uimpurity, nml=IMPURITY_RADIATION_LST, iostat=ios)
  CLOSE(uimpurity)
  IF (ios /= 0) THEN
     IF (MPIvar%glob_id == 0) WRITE(6,*) 'Could not read IMPURITY_RADIATION_LST from file: ', &
          &TRIM(ADJUSTL(input%impurity_model_path))
     STOP
  END IF

  IF (n_impurities < 1) THEN
     IF (MPIvar%glob_id == 0) WRITE(6,*) 'n_impurities must be at least 1 for impurity radiation'
     STOP
  END IF
  IF (n_impurities > max_impurity_entries) THEN
     IF (MPIvar%glob_id == 0) WRITE(6,*) 'n_impurities exceeds maximum supported entries: ', &
          &n_impurities, max_impurity_entries
     STOP
  END IF

  DO i = 1, n_impurities
     impurity_names(i) = TRIM(ADJUSTL(impurity_names(i)))
     SELECT CASE (TRIM(impurity_names(i)))
     CASE ('N', 'W')
     CASE DEFAULT
        IF (MPIvar%glob_id == 0) WRITE(6,*) 'Unsupported impurity radiation species: ', TRIM(impurity_names(i))
        STOP
     END SELECT

     IF (impurity_concentrations(i) < 0.d0) THEN
        IF (MPIvar%glob_id == 0) WRITE(6,*) 'Impurity concentration must be non-negative for species ', &
             &TRIM(impurity_names(i)), ': ', impurity_concentrations(i)
        STOP
     END IF
  END DO

  IF (ALLOCATED(phys%impurity_names)) DEALLOCATE(phys%impurity_names)
  IF (ALLOCATED(phys%impurity_concentrations)) DEALLOCATE(phys%impurity_concentrations)

  phys%n_impurities = n_impurities
  ALLOCATE(phys%impurity_names(n_impurities))
  ALLOCATE(phys%impurity_concentrations(n_impurities))
  phys%impurity_names = impurity_names(1:n_impurities)
  phys%impurity_concentrations = impurity_concentrations(1:n_impurities)
  input%impurity_concentration_path = TRIM(ADJUSTL(impurity_concentration_path))
  input%impurity_concentration_dimension = impurity_concentration_dimension

END SUBROUTINE read_impurity_radiation_input

END MODULE input_reader

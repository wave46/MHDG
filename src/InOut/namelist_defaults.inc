  ! Assign each namelist variable on every read. Declaration initializers imply SAVE.
  SUBROUTINE set_namelist_defaults()

    ! SWITCH_LST
    steady = .FALSE.
    read_gmsh = .FALSE.
    readMeshFromSol = .FALSE.
    set_2d_order = .FALSE.
    order_2d = 8
    gmsh2h5 = .FALSE.
    axisym = .TRUE.
    external_heating = .FALSE.
    impurity_radiation = .FALSE.
    init = 1
    driftdia = .FALSE.
    driftexb = .FALSE.
    testcase = 54
    OhmicSrc = .FALSE.
    ME = .FALSE.
    diff_reverse_Ip = .FALSE.
    target_variable = 0
    RMP = .FALSE.
    Ripple = .FALSE.
    psdtime = .FALSE.
    diffred = time_input_unset
    diffred_min_decrement = time_input_unset
    diffmin = 0.d0 ! Compatibility input; the case-86 diffusion floor is retired.
    shockcp = 0
    limrho = 0
    difcor = 0
    thresh = 0
    filter = .FALSE.
    ckeramp = .FALSE.
    saveNR = .FALSE.
    saveTau = .FALSE. ! Compatibility input; Gauss-point text dumps are retired.
    transport_1d = .FALSE.
    fixdPotLim = .FALSE.
    dirivortcore = .FALSE.
    dirivortlim = .FALSE.
    convvort = .FALSE.
    pertini = 0
    logrho = .FALSE.
    bxgradb = .FALSE.
#ifdef TEMPERATURE
    flux_limiter = .TRUE.
#else
    flux_limiter = .FALSE.
#endif
    import_diffusion_1D = .FALSE.
    neutral_perpendicular_diffusion = .TRUE.
    neutral_wall_sources_in_elements = .FALSE.
    neutral_flux_limiter_save_diagnostics = .FALSE.
    neutral_flux_limiter_save_2d = .FALSE.
    saveNR_debug = .FALSE.
    dd_metis = .TRUE.

    ! INPUT_LST
    field_path = ''
    field_dimensions = 0
    field_from_grid = .TRUE.
    compute_from_flux = .TRUE.
    field_direction_from_element_flux = .TRUE.
    divide_by_2pi = .FALSE.
    jtor_path = ''
    jtor_dimensions = 0
    external_heating_path = ''
    external_heating_from_grid = .FALSE.
    save_folder = './'
    puff_path = ''
    puff_dimension = 0
    target_density_path = ''
    target_density_dimension = 0
    target_density_xpr_path = ''
    target_density_xpr_dimension = 0
    zeff_path = ''
    zeff_dimension = 0
    diffusion_1D_path = ''
    transport_model_path = 'transport_model.nml'
    impurity_model_path = 'impurity_model.nml'
    density_chord = density_chord_unset

    ! NUMER_LST
    tau = 1.d0
    nrp = 40
    tNR = 2d-4
    tTM = 1d-8
    div = 1d5
    sc_coe = 0.d0
    sc_sen = 1.4d0
    minrho = 0.d0
    so_coe = 0.d0
    df_coe = 0.d0
    dc_coe = 100.d0
    thr = 1.d-12
    thrpre = 1.d-12
    stab = stab_automatic
    dumpnr_min = 0.1d0
    dumpnr_max = 1.d0
    dumpnr_width = 10.d0
    dumpnr_n0 = 10.d0
    ntor = 3
    ptor = 4
    tmax = 1.5708d0
    npartor = 1
    bohmtypebc = 0 ! Compatibility input; alternative Bohm assemblers are retired.
    exbdump = 1.d0
    neutralp_lambda = 0.d0
    newton_convergence = 'update'
    newton_formulation = 'incremental'
    residual_atol = 1.d-6
    residual_rtol = 1.d-4
    residual_scales = 1.d0
#if defined(TEMPERATURE) && !defined(TOR3D)
    newton_positivity_backtracking = .TRUE.
#else
    newton_positivity_backtracking = .FALSE.
#endif
    newton_backtrack_min = 0.01d0
    check_neutral_positivity = .TRUE.

    ! ADAPT_LST
#ifdef TEMPERATURE
    adaptivity = .TRUE.
    repair_initial_mesh = .TRUE.
    shockcp_adapt = 2
    evaluator = evaluator_gradient_length
#else
    adaptivity = .FALSE.
    repair_initial_mesh = .FALSE.
    shockcp_adapt = 0
    evaluator = 0
#endif
    param_est = -1
    thr_ind = 1d-5
    quant_ind = 1
    n_quant_ind = -1
    tol_est = 1.d-6
    difference = 1
    time_adapt = .FALSE.
    NR_adapt = .FALSE.
    freq_t_adapt = 1
    freq_NR_adapt = 5
    div_adapt = adaptivity
    max_divergence_refinements = 3
    rest_adapt = .FALSE.
    osc_adapt = adaptivity
    max_oscillation_refinements = 4
    osc_tol = -3.2d0
    osc_check = -3.6d0
    geometry_path = 'geometry.geo'
    max_elements = 30000
    projection_recovery_distance_ratio = 0.05d0
    align_mesh = adaptivity
    alignment_max_stretch = 20.d0
    velocity_local_sound = .FALSE.
#if defined(TEMPERATURE) && !defined(TOR3D)
    limit_transfer = .TRUE.
#else
    limit_transfer = .FALSE.
#endif
    gradient_spacing_ratio = 0.15d0
    gradient_fields = 0
    mesh_size_min = default_mesh_size_min
    mesh_size_max = default_mesh_size_max
    max_boundary_repairs = default_max_boundary_repairs

    ! GEOM_LST
    R0 = 3.4d0 ! For ripple, set the actual coil centre radius in metres.
    q = 3.5d0

    ! MAGN_LST
    amp_rmp = 5.d-5
    nbCoils_rmp = 8
    torElongCoils_rmp = 0.3926991d0
    parite = -1
    nbRow = 2
    amp_ripple = 5.d-4
    nbCoils_ripple = 18
    triang = 0.0d0
    ellip = 1.0d0

    ! TIME_LST
    dt0 = time_input_unset
    nts = 0
    tfi = time_input_unset
    tsw = 0
    tis = 1
    time_mode = ''
    time_units = ''
    t_start = 0.d0
    t_final = time_input_unset
    dt_reduce_on_failure = .FALSE.
    dt_grow_on_easy = .FALSE.
    dt_min = 0.d0
    dt_max = 0.d0
    dt_growth_factor = 1.2d0
    dt_growth_easy_steps = 2
    newton_predictor = .FALSE.
    newton_predictor_rate_limit = 0.35d0

    ! PHYS_LST
    ! Artificial startup diffusion [m^2/s]. Reduce with diffred before interpreting the solution.
    diff_n = 20.d0
    diff_u = 20.d0
    diff_e = 20.d0
    diff_ee = 20.d0
    diff_vort = 20.d0
    diff_nn = neutral_diffusion_unset
    diff_nn_min = neutral_diffusion_unset
    neutralp_ti_supp_eV = 1.d-6
    I_0 = 0.3d0
    heating_power = 0.d0
    heating_dr = 0.d0
    heating_dz = 0.d0
    heating_sigmar = 0.d0
    heating_sigmaz = 0.d0
    heating_equation = 3
    Re = 1.d0
    Re_pump = 0.95d0
    Re_n = 1.d0
#if defined(TEMPERATURE) && defined(NEUTRAL)
    Re_n_pump = 0.95d0
#else
    Re_n_pump = 1.d0
#endif
    apply_trim = .FALSE.
    recycle_plasma_diffusion = .FALSE.
    bohm_momentum_always_include_diffusion = .FALSE.
    puff = 0.d0
    feedback_propotional_gain = 0.d0
    feedback_integral_gain = 0.d0
    feedback_derivative_gain = 0.d0
    feedback_propotional_gain_xpr = 0.d0
    feedback_integral_gain_xpr = 0.d0
    feedback_derivative_gain_xpr = 0.d0
    cryopump_power = 0.d0
    puff_slope = 0.d0 ! Accepted only for old namelist compatibility.
    density_source = 0.d0
    ener_source_e = 0.d0
    ener_source_ee = 0.d0
    sigma_source = 0.05d0
    fluxg_trunc = 0.2d0
    part_source = 0.d0
    ener_source = 0.d0
    Zeff = 1.d0
    Pohmic = legacy_pohmic_unset
    Tbg = 50.d0
    bcflags = [1,50,1,1,55,56,50,2,50,50] ! Tags 2 and 9 are Bohm walls.
    bohmth = 0.01d0
    bohm_density_thresh = 0.01d0
    bohm_energy_thresh = 2d-4
    Gmbohm = 2.5d0
    Gmbohme = 4.5d0
    a = 25.d0
    Mref = 12.4926d0
    tie = -579.6657d0
    diff_pari = 10.d0
    diff_pare = 20.d0
    diff_pot = 4.d0
    epn = 2.5d0
    etapar = 1d-5
    Potfloat = 3.d0
    diagsource = 0.d0
    c_fli = 0.6d0
    c_fle = 0.3d0
    T_fluxlim_maxi = 150.d3
    T_fluxlim_maxe = 150.d3
    core_heat_conduction_mode = 'off'
#if defined(TEMPERATURE) && defined(NEUTRAL)
    neutral_flux_limiter_mode = 'lagged_flux_limiter'
#else
    neutral_flux_limiter_mode = 'off'
#endif
    neutral_flux_limiter_tn_source = 'ti'
    neutral_flux_limiter_tn_eV = 5.d0
    neutral_flux_limiter_eps = 0.d0
    neutral_flux_limiter_fs_fraction = 1.d0
    neutral_flux_limiter_fs_flux_min = 0.d0
    ionization_ion_energy_fraction = 0.d0
    heating_ion_fraction = heating_ion_fraction_unset
#ifdef KEQUATION
    diff_k_min = 10.d0
    diff_k_max = 10.d0
    k_max = 1.d10
#endif

    ! UTILS_LST
    PRINTint = 1
    dotiming = .FALSE.
    freqdisp = 1
    freqsave = 1
#if defined(NGAMMA) && !defined(VORTICITY)
    balance_diagnostics_mode = 'summary'
#else
    balance_diagnostics_mode = 'off'
#endif
    residual_diagnostics_mode = 'summary'
    line_integrated_density_diagnostics = .FALSE.

    ! LSSOLV_LST
#if !defined(WITH_PASTIX) && defined(WITH_PETSC)
    sollib = 3
#elif !defined(WITH_PASTIX) && defined(WITH_PSBLAS)
    sollib = 2
#else
    sollib = 1
#endif
    lstiming = .FALSE.
    kspitrace = 0
    rtol = 5d-12
    atol = 1d-50
    kspitmax = 2000
    igz = .TRUE.
    rprecond = 1
    Nrprecond = 1
    kspnorm = 2
    kspmethd = 'KSPBCGS'
    pctype = 'PCLU'
    gmresres = 30
    mglevels = 1
    mgtypeform = 1
    mgcycletype = 1
    itmax = 500
    itrace = 0
    rest = 0
    istop = 1
    tol = 1d-5
    kmethd = 'BICGSTAB'
    ptype = 'JACOBI'
    petsc_factor_solver = ''
    coo_assembly = .TRUE.
    smther = 'JACOBI'
    jsweeps = 1
    novr = 0
    restr = 'HALO'
    prol = 'NONE'
    solve = 'ILU'
    fill = 0
    thrsol = 1.d-4
    smther2 = 'NONE'
    jsweeps2 = 1
    novr2 = 0
    restr2 = 'HALO'
    prol2 = 'NONE'
    solve2 = 'ILU'
    fill2 = 0
    thrsol2 = 1.d-4
    mlcycle = 'VCYCLE'
    outer_sweeps = 4
    maxlevs = -3
    csize = -3
    aggr_prol = 'SMOOTHED'
    par_aggr_alg = 'DEC'
    aggr_ord = 'NATURAL'
    aggr_filter = 'NOFILTER'
    mncrratio = -1.5d0
    athres = -2.d0
    csolve = 'BJAC'
    csbsolve = 'ILU'
    cmat = 'DIST'
    cfill = 1
    cthres = 1.d-4
    cjswp = 1
  END SUBROUTINE set_namelist_defaults

  SUBROUTINE resolve_time_defaults()
    ! An empty startup block selects short physical-unit pseudo-steps.
    ! Explicit intervals retain the historical mode and units when omitted.
    IF (time_mode == '' .AND. time_units == '' .AND. dt0 == time_input_unset .AND. nts == 0 .AND. &
        tfi == time_input_unset .AND. t_final == time_input_unset .AND. .NOT. (steady .OR. ME .OR. newton_predictor)) THEN
       ! Distinguish an omitted psdtime from an explicit false.
       psdtime = .TRUE.
       REWIND (uinput)
       READ (uinput, SWITCH_LST)
       time_units = 'seconds'
       dt0 = 1.d-4
       nts = 5
       IF (psdtime) THEN
          time_mode = 'adaptive'
          IF (dt_min == 0.d0) dt_min = 1.d-6
       ENDIF
    ENDIF
    IF (time_mode == '') time_mode = 'legacy'
    IF (time_units == '') time_units = 'normalized'
    IF (dt0 == time_input_unset) dt0 = 0.d0
  END SUBROUTINE resolve_time_defaults

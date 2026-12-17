SUBMODULE (transport_models_1d) transport_models_1d_io
IMPLICIT NONE

CONTAINS

  MODULE SUBROUTINE tm1d_load_prescribed(this, path, operation)
    USE, INTRINSIC :: ieee_arithmetic, ONLY: ieee_is_finite
    USE MPI_OMP, ONLY: MPIvar
    CLASS(transport_model_1d_t), INTENT(INOUT) :: this
    CHARACTER(LEN=*), INTENT(IN) :: path, operation
    INTEGER(HID_T) :: file_id
    INTEGER :: ierr, n
    LOGICAL :: has_size
    REAL*8 :: declared_size
    REAL*8, ALLOCATABLE :: rho(:)

    IF (operation /= 'replace' .AND. operation /= 'add') ERROR STOP 'Invalid profile_operation'
    IF (MPIvar%glob_id == 0) WRITE(6,*) 'Prescribed transport (', TRIM(operation), '): ', TRIM(path)
    CALL HDF5_open(path, file_id, ierr)
    IF (ierr /= 0) ERROR STOP 'Cannot open prescribed transport profile'
    CALL HDF5_real_vector_reading(file_id, 'rho_pol', rho, ierr)
    IF (ierr /= 0) ERROR STOP 'Expected a rho_pol vector'
    n = SIZE(rho)
    IF (n < 2 .OR. .NOT. ALL(ieee_is_finite(rho))) ERROR STOP 'rho_pol requires at least two finite points'
    IF (rho(1) < 0.d0 .OR. ANY(rho(2:) <= rho(:n-1))) ERROR STOP 'rho_pol must be nonnegative and strictly increasing'

    ! Older files also store a scalar count. Allocate using the dataset length.
    CALL H5Lexists_f(file_id, 'size', has_size, ierr)
    IF (ierr < 0) ERROR STOP 'Cannot inspect prescribed transport profile'
    IF (has_size) THEN
       CALL HDF5_real_reading(file_id, declared_size, 'size', ierr)
       IF (ierr /= 0) ERROR STOP 'Expected a scalar profile size'
       IF (declared_size /= n) ERROR STOP 'Profile size disagrees with rho_pol'
    ENDIF

    CALL this%init(n)
    this%profile_operation = operation
    this%rho_grid = rho
    CALL read_diffusivity('d', this%d_fs)
    CALL read_diffusivity('mu', this%nu_mom_fs)
    CALL read_diffusivity('chii', this%chi_i_fs)
    CALL read_diffusivity('chie', this%chi_e_fs)
    CALL HDF5_close(file_id)
  CONTAINS
    SUBROUTINE read_diffusivity(name, values)
      CHARACTER(LEN=*), INTENT(IN) :: name
      REAL*8, INTENT(OUT) :: values(:)

      CALL HDF5_array1D_reading(file_id, values, name, ierr, check_shape=.TRUE.)
      IF (ierr /= 0) THEN
         WRITE(6,*) 'Expected ', n, ' values for ', name
         ERROR STOP 'Invalid prescribed transport dataset'
      ENDIF
      IF (.NOT. ALL(ieee_is_finite(values)) .OR. ANY(values < 0.d0)) THEN
         WRITE(6,*) 'Invalid diffusivity in ', name
         ERROR STOP 'Prescribed diffusivities must be finite and nonnegative'
      ENDIF
      values = values*simpar%refval_time/simpar%refval_length**2
    END SUBROUTINE read_diffusivity
  END SUBROUTINE tm1d_load_prescribed

  MODULE SUBROUTINE tm1d_write_hdf5(this, parent_group_id)
    CLASS(transport_model_1d_t), INTENT(IN) :: this
    INTEGER(HID_T), INTENT(IN) :: parent_group_id
    INTEGER(HID_T) :: profiles_group_id, coeffs_group_id, params_group_id, diagnostics_group_id
    INTEGER :: ierr
    INTEGER :: pinch_equations(4), band_equations(4)
    REAL*8 :: sol_start, sol_end, pfr_start, pfr_end
    REAL*8 :: band_rho(5), band_start, plateau_start, plateau_end, band_end, center

    IF (.NOT. switch%transport_1d) RETURN
    IF (.NOT. this%is_initialized) RETURN
    IF (this%nrho <= 0) RETURN

    IF (this%profile_operation /= '') THEN
       CALL HDF5_group_create('profiles', parent_group_id, profiles_group_id, ierr)
       CALL HDF5_array1D_saving(profiles_group_id, this%rho_grid, this%nrho, 'rho_grid')
       CALL HDF5_group_close(profiles_group_id, ierr)
    ENDIF
    CALL HDF5_group_create('coefficients', parent_group_id, coeffs_group_id, ierr)
    CALL HDF5_array1D_saving(coeffs_group_id, this%chi_i_fs, SIZE(this%chi_i_fs), 'chi_i_fs')
    CALL HDF5_array1D_saving(coeffs_group_id, this%chi_e_fs, SIZE(this%chi_e_fs), 'chi_e_fs')
    CALL HDF5_array1D_saving(coeffs_group_id, this%d_fs, SIZE(this%d_fs), 'd_fs')
    CALL HDF5_array1D_saving(coeffs_group_id, this%nu_mom_fs, SIZE(this%nu_mom_fs), 'nu_mom_fs')
    CALL HDF5_array1D_saving(coeffs_group_id, this%vpinch_fs, SIZE(this%vpinch_fs), 'vpinch_fs')
    CALL HDF5_group_close(coeffs_group_id, ierr)

    CALL HDF5_group_create('params', parent_group_id, params_group_id, ierr)
    IF (this%profile_operation /= '') THEN
       CALL HDF5_string_saving(params_group_id, 'prescribed', 'transport_model')
       CALL HDF5_string_saving(params_group_id, TRIM(this%profile_operation), 'profile_operation')
    ELSE
       CALL HDF5_string_saving(params_group_id, 'bohm_gyrobohm', 'transport_model')
    ENDIF
    CALL HDF5_real_saving(params_group_id, this%config%transport_1d_relaxation, 'transport_1d_relaxation')
    CALL HDF5_real_saving(params_group_id, this%config%rho_core, 'rho_core')
    CALL HDF5_real_saving(params_group_id, this%config%rho_edge, 'rho_edge')
    CALL HDF5_real_saving(params_group_id, this%config%rho_diffusion_model_max, 'rho_diffusion_model_max')
    CALL HDF5_string_saving(params_group_id, &
         TRIM(tm1d_region_policy_name(this%config%transport_region_policy)), &
         'transport_region_policy')
    CALL HDF5_integer_saving(params_group_id, this%config%transport_region_policy, &
         'transport_region_policy_id')
    CALL HDF5_real_saving(params_group_id, this%config%rho_blend_width, 'rho_blend_width')
    CALL HDF5_real_saving(params_group_id, this%config%diff_n_min, 'diff_n_min')
    CALL HDF5_real_saving(params_group_id, this%config%diff_u_min, 'diff_u_min')
    CALL HDF5_real_saving(params_group_id, this%config%diff_e_min, 'diff_e_min')
    CALL HDF5_real_saving(params_group_id, this%config%diff_ee_min, 'diff_ee_min')
    CALL HDF5_real_saving(params_group_id, this%config%c_bohm_i, 'c_bohm_i')
    CALL HDF5_real_saving(params_group_id, this%config%c_gyrobohm_i, 'c_gyrobohm_i')
    CALL HDF5_real_saving(params_group_id, this%config%c_bohm_e, 'c_bohm_e')
    CALL HDF5_real_saving(params_group_id, this%config%c_gyrobohm_e, 'c_gyrobohm_e')
    CALL HDF5_real_saving(params_group_id, this%config%c_bohm_n, 'c_bohm_n')
    CALL HDF5_real_saving(params_group_id, this%config%c_bohm_n_rho_slope, &
         'c_bohm_n_rho_slope')
    CALL HDF5_real_saving(params_group_id, this%config%prandtl, 'prandtl')
    CALL HDF5_integer_saving(params_group_id, this%config%pinch_model, 'pinch_model')
    pinch_equations = PACK([1, 2, 3, 4], this%config%pinch_enabled, [0, 0, 0, 0])
    CALL HDF5_array1D_saving_int(params_group_id, pinch_equations, SIZE(pinch_equations), 'pinch_equations')
    CALL HDF5_real_saving(params_group_id, this%config%c_pinch, 'c_pinch')
    CALL HDF5_real_saving(params_group_id, this%config%nu_th, 'nu_th')
    CALL HDF5_real_saving(params_group_id, this%config%vpinch_const, 'vpinch_const')
    CALL HDF5_real_saving(params_group_id, this%config%rho_pinch_axis_width, 'rho_pinch_axis_width')
    CALL HDF5_real_saving(params_group_id, this%config%rho_pinch_model_max, 'rho_pinch_model_max')
    CALL HDF5_real_saving(params_group_id, this%config%rho_pinch_edge_width, 'rho_pinch_edge_width')
    IF (ANY(this%config%band_enabled)) THEN
       band_equations = PACK([1, 2, 3, 4], this%config%band_enabled, [0, 0, 0, 0])
       CALL tm1d_band_edges(this%config, band_start, plateau_start, plateau_end, band_end)
       CALL HDF5_array1D_saving_int(params_group_id, band_equations, 4, 'band_equations')
       CALL HDF5_array1D_saving(params_group_id, this%config%band_diff, 4, 'band_diff')
       CALL HDF5_string_saving(params_group_id, TRIM(this%config%diffusion_coordinate), 'band_coordinate')
       CALL HDF5_real_saving(params_group_id, this%config%band_center, 'band_center')
       CALL HDF5_real_saving(params_group_id, this%config%band_width, 'band_width')
       CALL HDF5_real_saving(params_group_id, plateau_start-band_start, 'band_transition_width')
       CALL this%band_edges(band_start, plateau_start, plateau_end, band_end, center)
       band_rho = [band_start,plateau_start,center,plateau_end,band_end]
       CALL HDF5_array1D_saving(params_group_id, band_rho, 5, 'band_rho')
    ENDIF
    IF (ANY(this%config%far_sol_min > 0.d0)) THEN
       CALL this%far_sol_edges(sol_start, sol_end, pfr_start, pfr_end)
       CALL HDF5_array1D_saving(params_group_id, this%config%far_sol_min, 4, 'far_sol_min')
       CALL HDF5_string_saving(params_group_id, TRIM(this%config%diffusion_coordinate), 'far_sol_coordinate')
       CALL HDF5_real_saving(params_group_id, this%config%far_sol_start, 'far_sol_start')
       CALL HDF5_real_saving(params_group_id, this%config%far_sol_width, 'far_sol_width')
       CALL HDF5_real_saving(params_group_id, this%config%far_sol_pfr_scale, 'far_sol_pfr_scale')
       CALL HDF5_array1D_saving(params_group_id, [sol_start,sol_end], 2, 'far_sol_rho')
       CALL HDF5_array1D_saving(params_group_id, [pfr_start,pfr_end], 2, 'far_sol_pfr_rho')
    ENDIF
    CALL HDF5_group_close(params_group_id, ierr)

    CALL HDF5_group_create('diagnostics', parent_group_id, diagnostics_group_id, ierr)
    CALL HDF5_array1D_saving(diagnostics_group_id, this%profile_relative_defect, 5, 'coefficient_relative_defect')
    CALL HDF5_string_saving(diagnostics_group_id, 'D,nu_mom,chi_i,chi_e,vpinch', 'coefficient_order')
    CALL HDF5_group_close(diagnostics_group_id, ierr)
  END SUBROUTINE tm1d_write_hdf5

END SUBMODULE transport_models_1d_io

MODULE transport_models_1d
  USE HDF5
  USE HDF5_io_module
  USE globals
  USE flux_surface_transport_data, ONLY: flux_surface_transport_t
  USE interpolation, ONLY: find_cell_and_local_coordinate
  USE physics, ONLY: cons2phys
  USE smooth_transition, ONLY: smoothstep01
  USE transport_models_1d_config, ONLY: transport_model_config_t, &
       tm1d_config_reset, tm1d_config_apply, tm1d_region_policy_name, &
       tm1d_region_is_included, tm1d_build_pinch_velocity, &
       tm1d_particle_taper_factor, tm1d_band_edges, tm1d_validate_far_rho
  USE transport_models_1d_derived, ONLY: transport_model_derived_t
  IMPLICIT NONE

  PRIVATE
  PUBLIC :: transport_model_1d_t, transport_model_1d

  PUBLIC :: legacy_diffusion, apply_transport_diffusion

  REAL*8, PARAMETER :: model_tol = 1.d-12

  TYPE :: transport_model_1d_t
     CHARACTER(LEN=8) :: profile_operation = '' ! Empty for calculated profiles
     LOGICAL :: is_initialized = .FALSE.
     LOGICAL :: profile_history_ready = .FALSE.
     INTEGER :: profile_geometry_generation = -1
     ! Current proposal-to-used relative L2 defects: D, mu, chi_i, chi_e, V.
     REAL*8 :: profile_relative_defect(5) = 0.d0
     INTEGER :: nrho = 0
     REAL*8, ALLOCATABLE :: rho_grid(:)
     TYPE(transport_model_config_t) :: config
     INTEGER :: diffusion_geometry_generation = -1
     REAL*8 :: band_start_rho = 0.d0, plateau_start_rho = 0.d0
     REAL*8 :: band_center_rho = 0.d0, plateau_end_rho = 0.d0, band_end_rho = 0.d0
     REAL*8 :: far_sol_start_rho = 0.d0, far_sol_end_rho = 0.d0
     REAL*8, ALLOCATABLE :: chi_i_fs(:)
     REAL*8, ALLOCATABLE :: chi_e_fs(:)
     REAL*8, ALLOCATABLE :: d_fs(:)
     REAL*8, ALLOCATABLE :: nu_mom_fs(:)
     REAL*8, ALLOCATABLE :: vpinch_fs(:)
   CONTAINS
     PROCEDURE :: load_prescribed => tm1d_load_prescribed
     PROCEDURE :: init => tm1d_init
     PROCEDURE :: destroy => tm1d_destroy
     PROCEDURE :: reset_profile_history => tm1d_reset_profile_history
     PROCEDURE :: set_config => tm1d_set_config
     PROCEDURE :: prepare_diffusion_shapes => tm1d_prepare_diffusion_shapes
     PROCEDURE :: band_edges => tm1d_band_rho_edges
     PROCEDURE :: far_sol_edges => tm1d_far_sol_rho_edges
     PROCEDURE :: update_from_flux_surfaces => tm1d_update_from_flux_surfaces
     PROCEDURE :: compute_pinch_profile => tm1d_compute_pinch_profile
     PROCEDURE :: interp_transport => tm1d_interp_transport
     PROCEDURE :: compute_1D_pinch_matrix => tm1d_compute_1D_pinch_matrix
     PROCEDURE :: apply_1D_diffusion => tm1d_apply_1D_diffusion
     PROCEDURE :: write_hdf5 => tm1d_write_hdf5
     FINAL :: tm1d_finalize
  END TYPE transport_model_1d_t

  TYPE(transport_model_1d_t), SAVE :: transport_model_1d, legacy_diffusion

  INTERFACE
     MODULE SUBROUTINE tm1d_load_prescribed(this, path, operation)
       CLASS(transport_model_1d_t), INTENT(INOUT) :: this
       CHARACTER(LEN=*), INTENT(IN) :: path, operation
     END SUBROUTINE tm1d_load_prescribed
     MODULE SUBROUTINE tm1d_prepare_diffusion_shapes(this)
       CLASS(transport_model_1d_t), INTENT(INOUT) :: this
     END SUBROUTINE tm1d_prepare_diffusion_shapes
     MODULE SUBROUTINE tm1d_band_rho_edges(this, band_start, plateau_start, plateau_end, band_end, center)
       CLASS(transport_model_1d_t), INTENT(IN) :: this
       REAL*8, INTENT(OUT) :: band_start, plateau_start, plateau_end, band_end
       REAL*8, INTENT(OUT), OPTIONAL :: center
     END SUBROUTINE tm1d_band_rho_edges
     MODULE SUBROUTINE tm1d_far_sol_rho_edges(this, sol_start, sol_end, pfr_start, pfr_end)
       CLASS(transport_model_1d_t), INTENT(IN) :: this
       REAL*8, INTENT(OUT) :: sol_start, sol_end, pfr_start, pfr_end
     END SUBROUTINE tm1d_far_sol_rho_edges
     MODULE SUBROUTINE tm1d_update_from_flux_surfaces(this, fs_data)
       CLASS(transport_model_1d_t), INTENT(INOUT) :: this
       TYPE(flux_surface_transport_t), INTENT(IN) :: fs_data
     END SUBROUTINE tm1d_update_from_flux_surfaces
     MODULE SUBROUTINE tm1d_compute_collisionality_profile(this, work)
       CLASS(transport_model_1d_t), INTENT(IN) :: this
       TYPE(transport_model_derived_t), INTENT(INOUT) :: work
     END SUBROUTINE tm1d_compute_collisionality_profile
     MODULE SUBROUTINE tm1d_compute_bohm_profile(this, work)
       CLASS(transport_model_1d_t), INTENT(IN) :: this
       TYPE(transport_model_derived_t), INTENT(INOUT) :: work
     END SUBROUTINE tm1d_compute_bohm_profile
     MODULE SUBROUTINE tm1d_compute_gyrobohm_profile(this, work)
       CLASS(transport_model_1d_t), INTENT(IN) :: this
       TYPE(transport_model_derived_t), INTENT(INOUT) :: work
     END SUBROUTINE tm1d_compute_gyrobohm_profile
     MODULE SUBROUTINE tm1d_compute_mixed_transport(this, work)
       CLASS(transport_model_1d_t), INTENT(INOUT) :: this
       TYPE(transport_model_derived_t), INTENT(INOUT) :: work
     END SUBROUTINE tm1d_compute_mixed_transport
     MODULE SUBROUTINE tm1d_build_projected_gradients(fs_data, work)
       TYPE(flux_surface_transport_t), INTENT(IN) :: fs_data
       TYPE(transport_model_derived_t), INTENT(INOUT) :: work
     END SUBROUTINE tm1d_build_projected_gradients
     MODULE SUBROUTINE tm1d_compute_pinch_profile(this, work)
       CLASS(transport_model_1d_t), INTENT(INOUT) :: this
       TYPE(transport_model_derived_t), INTENT(IN) :: work
     END SUBROUTINE tm1d_compute_pinch_profile
     MODULE SUBROUTINE tm1d_compute_militello_pinch(this, work)
       CLASS(transport_model_1d_t), INTENT(INOUT) :: this
       TYPE(transport_model_derived_t), INTENT(IN) :: work
     END SUBROUTINE tm1d_compute_militello_pinch
     MODULE SUBROUTINE tm1d_compute_geometric_pinch(this, work)
       CLASS(transport_model_1d_t), INTENT(INOUT) :: this
       TYPE(transport_model_derived_t), INTENT(IN) :: work
     END SUBROUTINE tm1d_compute_geometric_pinch
     MODULE SUBROUTINE tm1d_compute_constant_pinch(this)
       CLASS(transport_model_1d_t), INTENT(INOUT) :: this
     END SUBROUTINE tm1d_compute_constant_pinch
     MODULE SUBROUTINE tm1d_compute_1D_pinch_matrix(this, b, rho, APinch, &
          region, outward_normal)
       CLASS(transport_model_1d_t), INTENT(IN) :: this
       REAL*8, INTENT(IN) :: b(:), rho
       REAL*8, INTENT(OUT) :: APinch(:,:)
       INTEGER, INTENT(IN) :: region
       REAL*8, INTENT(IN) :: outward_normal(:)
     END SUBROUTINE tm1d_compute_1D_pinch_matrix
     MODULE REAL*8 FUNCTION tm1d_pinch_window(this, rho)
       CLASS(transport_model_1d_t), INTENT(IN) :: this
       REAL*8, INTENT(IN) :: rho
     END FUNCTION tm1d_pinch_window
     MODULE REAL*8 FUNCTION tm1d_axis_ramp(rho, width)
       REAL*8, INTENT(IN) :: rho, width
     END FUNCTION tm1d_axis_ramp
     MODULE REAL*8 FUNCTION tm1d_edge_cutoff(rho, rho_max, width)
       REAL*8, INTENT(IN) :: rho, rho_max, width
     END FUNCTION tm1d_edge_cutoff
     MODULE REAL*8 FUNCTION tm1d_blend_weight(this, rho)
       CLASS(transport_model_1d_t), INTENT(IN) :: this
       REAL*8, INTENT(IN) :: rho
     END FUNCTION tm1d_blend_weight
     MODULE SUBROUTINE tm1d_interp_profile(this, rho, profile, value)
       CLASS(transport_model_1d_t), INTENT(IN) :: this
       REAL*8, INTENT(IN) :: rho
       REAL*8, INTENT(IN) :: profile(:)
       REAL*8, INTENT(OUT) :: value
     END SUBROUTINE tm1d_interp_profile
     MODULE SUBROUTINE tm1d_write_hdf5(this, parent_group_id)
       CLASS(transport_model_1d_t), INTENT(IN) :: this
       INTEGER(HID_T), INTENT(IN) :: parent_group_id
     END SUBROUTINE tm1d_write_hdf5
     MODULE SUBROUTINE tm1d_interp_transport(this, rho, chi_i, chi_e, d, nu_mom, vpinch)
       CLASS(transport_model_1d_t), INTENT(IN) :: this
       REAL*8, INTENT(IN) :: rho
       REAL*8, INTENT(OUT) :: chi_i, chi_e, d, nu_mom, vpinch
     END SUBROUTINE tm1d_interp_transport
     MODULE SUBROUTINE tm1d_apply_1D_diffusion(this, rho_pol_norm, diff_iso, &
          diff_ani, region)
       CLASS(transport_model_1d_t), INTENT(IN) :: this
       REAL*8, INTENT(IN) :: rho_pol_norm(:)
       REAL*8, INTENT(INOUT) :: diff_iso(:, :, :), diff_ani(:, :, :)
       INTEGER, INTENT(IN) :: region(:)
     END SUBROUTINE tm1d_apply_1D_diffusion
  END INTERFACE

CONTAINS

  SUBROUTINE apply_transport_diffusion(rho, diff_iso, diff_ani, region)
    REAL*8, INTENT(IN) :: rho(:)
    REAL*8, INTENT(INOUT) :: diff_iso(:,:,:), diff_ani(:,:,:)
    INTEGER, INTENT(IN) :: region(:)

    ! Legacy decks may add a profile before applying the reduced model.
    IF (switch%import_diffusion_1D) CALL legacy_diffusion%apply_1D_diffusion(rho, diff_iso, diff_ani, region)
    IF (switch%transport_1d) CALL transport_model_1d%apply_1D_diffusion(rho, diff_iso, diff_ani, region)
  END SUBROUTINE apply_transport_diffusion

  SUBROUTINE tm1d_init(this, nrho, rho_edge, rho_core, rho_diffusion_model_max)
    CLASS(transport_model_1d_t), INTENT(INOUT) :: this
    INTEGER, INTENT(IN) :: nrho
    REAL*8, INTENT(IN), OPTIONAL :: rho_edge, rho_core, rho_diffusion_model_max

    CALL tm1d_clear_storage(this)

    this%nrho = MAX(0, nrho)
    CALL tm1d_config_apply(this%config, simpar%refval_time, simpar%refval_length, &
         rho_edge=rho_edge, rho_core=rho_core, rho_diffusion_model_max=rho_diffusion_model_max)

    IF (this%nrho <= 0) RETURN

    ALLOCATE(this%chi_i_fs(this%nrho))
    ALLOCATE(this%chi_e_fs(this%nrho))
    ALLOCATE(this%d_fs(this%nrho))
    ALLOCATE(this%nu_mom_fs(this%nrho))
    ALLOCATE(this%vpinch_fs(this%nrho))
    ALLOCATE(this%rho_grid(this%nrho))

    this%chi_i_fs = 0.d0
    this%chi_e_fs = 0.d0
    this%d_fs = 0.d0
    this%nu_mom_fs = 0.d0
    this%vpinch_fs = 0.d0
    this%rho_grid = 0.d0
    this%is_initialized = .TRUE.
  END SUBROUTINE tm1d_init

  SUBROUTINE tm1d_destroy(this)
    CLASS(transport_model_1d_t), INTENT(INOUT) :: this

    CALL tm1d_clear_storage(this)
    CALL tm1d_config_reset(this%config)
  END SUBROUTINE tm1d_destroy

  SUBROUTINE tm1d_clear_storage(this)
    CLASS(transport_model_1d_t), INTENT(INOUT) :: this

    IF (ALLOCATED(this%chi_i_fs)) DEALLOCATE(this%chi_i_fs)
    IF (ALLOCATED(this%chi_e_fs)) DEALLOCATE(this%chi_e_fs)
    IF (ALLOCATED(this%d_fs)) DEALLOCATE(this%d_fs)
    IF (ALLOCATED(this%nu_mom_fs)) DEALLOCATE(this%nu_mom_fs)
    IF (ALLOCATED(this%vpinch_fs)) DEALLOCATE(this%vpinch_fs)
    IF (ALLOCATED(this%rho_grid)) DEALLOCATE(this%rho_grid)

    CALL this%reset_profile_history()
    this%profile_operation = ''
    this%is_initialized = .FALSE.
    this%nrho = 0
    this%diffusion_geometry_generation = -1
  END SUBROUTINE tm1d_clear_storage

  SUBROUTINE tm1d_reset_profile_history(this)
    CLASS(transport_model_1d_t), INTENT(INOUT) :: this

    this%profile_history_ready = .FALSE.
    this%profile_geometry_generation = -1
    this%profile_relative_defect = 0.d0
  END SUBROUTINE tm1d_reset_profile_history

  SUBROUTINE tm1d_set_config(this, rho_edge, rho_core, rho_diffusion_model_max, &
       transport_region_policy, c_bohm_i, c_gyrobohm_i, c_bohm_e, &
       c_gyrobohm_e, c_bohm_n, c_bohm_n_rho_slope, prandtl, pinch_model, &
       c_pinch, nu_th, &
       vpinch_const_phys, rho_pinch_axis_width, rho_pinch_model_max, &
       rho_pinch_edge_width, rho_blend_width, diff_n_min_phys, diff_u_min_phys, &
       diff_e_min_phys, diff_ee_min_phys, pinch_equations, transport_1d_relaxation, &
       band_equations, band_diff_phys, band_center, band_width, band_transition_width, diffusion_coordinate, &
       far_sol_min_phys, far_sol_start, far_sol_width, far_sol_pfr_scale)
    CLASS(transport_model_1d_t), INTENT(INOUT) :: this
    REAL*8, INTENT(IN), OPTIONAL :: rho_edge, rho_core, rho_diffusion_model_max, c_bohm_i, c_gyrobohm_i, c_bohm_e, c_gyrobohm_e, c_bohm_n, c_bohm_n_rho_slope, prandtl, c_pinch, nu_th, vpinch_const_phys, rho_pinch_axis_width, rho_pinch_model_max, rho_pinch_edge_width, rho_blend_width, diff_n_min_phys, diff_u_min_phys, diff_e_min_phys, diff_ee_min_phys
    REAL*8, INTENT(IN), OPTIONAL :: transport_1d_relaxation
    REAL*8, INTENT(IN), OPTIONAL :: band_diff_phys(4), band_center, band_width, band_transition_width
    REAL*8, INTENT(IN), OPTIONAL :: far_sol_min_phys(4), far_sol_start, far_sol_width, far_sol_pfr_scale
    INTEGER, INTENT(IN), OPTIONAL :: pinch_model
    INTEGER, INTENT(IN), OPTIONAL :: pinch_equations(:)
    INTEGER, INTENT(IN), OPTIONAL :: band_equations(:)
    CHARACTER(LEN=*), INTENT(IN), OPTIONAL :: transport_region_policy
    CHARACTER(LEN=*), INTENT(IN), OPTIONAL :: diffusion_coordinate
    TYPE(transport_model_config_t) :: previous

    previous = this%config

    CALL tm1d_config_apply(this%config, simpar%refval_time, simpar%refval_length, &
         rho_edge=rho_edge, rho_core=rho_core, rho_diffusion_model_max=rho_diffusion_model_max, &
         transport_region_policy=transport_region_policy, &
         c_bohm_i=c_bohm_i, c_gyrobohm_i=c_gyrobohm_i, c_bohm_e=c_bohm_e, &
         c_gyrobohm_e=c_gyrobohm_e, c_bohm_n=c_bohm_n, &
         c_bohm_n_rho_slope=c_bohm_n_rho_slope, prandtl=prandtl, &
         pinch_model=pinch_model, c_pinch=c_pinch, nu_th=nu_th, &
         pinch_equations=pinch_equations, &
         vpinch_const_phys=vpinch_const_phys, rho_pinch_axis_width=rho_pinch_axis_width, &
         rho_pinch_model_max=rho_pinch_model_max, rho_pinch_edge_width=rho_pinch_edge_width, &
         rho_blend_width=rho_blend_width, diff_n_min_phys=diff_n_min_phys, &
         diff_u_min_phys=diff_u_min_phys, diff_e_min_phys=diff_e_min_phys, &
         diff_ee_min_phys=diff_ee_min_phys, transport_1d_relaxation=transport_1d_relaxation, &
         band_equations=band_equations, band_diff_phys=band_diff_phys, &
         band_center=band_center, band_width=band_width, band_transition_width=band_transition_width, &
         diffusion_coordinate=diffusion_coordinate, far_sol_min_phys=far_sol_min_phys, &
         far_sol_start=far_sol_start, far_sol_width=far_sol_width, far_sol_pfr_scale=far_sol_pfr_scale)
    IF (previous%transport_1d_relaxation /= this%config%transport_1d_relaxation .OR. &
         previous%transport_region_policy /= this%config%transport_region_policy) CALL this%reset_profile_history()
    IF (previous%diffusion_coordinate /= this%config%diffusion_coordinate .OR. &
         previous%band_center /= this%config%band_center .OR. &
         previous%band_width /= this%config%band_width .OR. &
         previous%band_transition_width /= this%config%band_transition_width .OR. &
         (ANY(previous%band_enabled) .NEQV. ANY(this%config%band_enabled)) .OR. &
         (ANY(previous%far_sol_min > 0.d0) .NEQV. ANY(this%config%far_sol_min > 0.d0)) .OR. &
         previous%far_sol_start /= this%config%far_sol_start .OR. &
         previous%far_sol_width /= this%config%far_sol_width .OR. &
         previous%far_sol_pfr_scale /= this%config%far_sol_pfr_scale) this%diffusion_geometry_generation = -1
  END SUBROUTINE tm1d_set_config

  SUBROUTINE tm1d_finalize(this)
    TYPE(transport_model_1d_t), INTENT(INOUT) :: this

    CALL this%destroy()
  END SUBROUTINE tm1d_finalize

END MODULE transport_models_1d

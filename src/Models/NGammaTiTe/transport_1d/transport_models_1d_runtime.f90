SUBMODULE (transport_models_1d) transport_models_1d_runtime
USE magnetic_geometry_state, ONLY: magnetic_geometry_cache
USE magnetic_topology, ONLY: magnetic_region_core, magnetic_region_main_sol, magnetic_region_private_flux
IMPLICIT NONE

CONTAINS

  MODULE SUBROUTINE tm1d_interp_transport(this, rho, chi_i, chi_e, d, nu_mom, vpinch)
    CLASS(transport_model_1d_t), INTENT(IN) :: this
    REAL*8, INTENT(IN) :: rho
    REAL*8, INTENT(OUT) :: chi_i, chi_e, d, nu_mom, vpinch
    INTEGER :: i
    REAL*8 :: a

    chi_i = 0.d0
    chi_e = 0.d0
    d = 0.d0
    nu_mom = 0.d0
    vpinch = 0.d0

    IF (.NOT. this%is_initialized) RETURN
    IF (this%nrho <= 0) RETURN
    IF (this%profile_operation /= '') THEN
       ! A prescribed table includes the axis and clamps at both endpoints.
       CALL find_cell_and_local_coordinate(this%nrho, this%rho_grid, rho, i, a)
       d = (1.d0-a)*this%d_fs(i) + a*this%d_fs(i+1)
       nu_mom = (1.d0-a)*this%nu_mom_fs(i) + a*this%nu_mom_fs(i+1)
       chi_i = (1.d0-a)*this%chi_i_fs(i) + a*this%chi_i_fs(i+1)
       chi_e = (1.d0-a)*this%chi_e_fs(i) + a*this%chi_e_fs(i+1)
       RETURN
    ENDIF
    IF (rho <= model_tol) RETURN

    CALL tm1d_interp_profile(this, rho, this%chi_i_fs, chi_i)
    CALL tm1d_interp_profile(this, rho, this%chi_e_fs, chi_e)
    CALL tm1d_interp_profile(this, rho, this%d_fs, d)
    CALL tm1d_interp_profile(this, rho, this%nu_mom_fs, nu_mom)
    CALL tm1d_interp_profile(this, rho, this%vpinch_fs, vpinch)
  END SUBROUTINE tm1d_interp_transport

  MODULE SUBROUTINE tm1d_apply_1D_diffusion(this, rho_pol_norm, diff_iso, &
       diff_ani, region)
    CLASS(transport_model_1d_t), INTENT(IN) :: this
    REAL*8, INTENT(IN) :: rho_pol_norm(:)
    REAL*8, INTENT(INOUT) :: diff_iso(:, :, :), diff_ani(:, :, :)
    INTEGER, INTENT(IN) :: region(:)
    IF (.NOT. this%is_initialized) RETURN
    IF (SIZE(diff_iso, 3) /= SIZE(rho_pol_norm)) RETURN
    IF (SIZE(diff_ani, 3) /= SIZE(rho_pol_norm)) RETURN
    IF (SIZE(region) /= SIZE(rho_pol_norm)) RETURN

    CALL tm1d_apply_background_diffusion(this, rho_pol_norm, diff_iso, diff_ani, region)
    IF ((ANY(this%config%band_enabled) .OR. ANY(this%config%far_sol_min > 0.d0)) .AND. &
         .NOT. magnetic_geometry_cache%is_initialized) &
         ERROR STOP 'Diffusion shapes require the magnetic geometry cache'
    CALL tm1d_apply_transport_band(this, rho_pol_norm, diff_iso, diff_ani, region)
    CALL tm1d_apply_far_sol_minimum(this, rho_pol_norm, diff_iso, diff_ani, region)
  END SUBROUTINE tm1d_apply_1D_diffusion

  SUBROUTINE tm1d_apply_background_diffusion(this, rho_pol_norm, diff_iso, diff_ani, region)
    CLASS(transport_model_1d_t), INTENT(IN) :: this
    REAL*8, INTENT(IN) :: rho_pol_norm(:)
    REAL*8, INTENT(INOUT) :: diff_iso(:, :, :), diff_ani(:, :, :)
    INTEGER, INTENT(IN) :: region(:)
    INTEGER :: g, eq
    REAL*8 :: rho_g, w, chi_i, chi_e, d, nu_mom, vpinch, coeff(4)

    DO g = 1, SIZE(rho_pol_norm)
       IF (.NOT. tm1d_region_is_included(&
            this%config%transport_region_policy, region(g))) CYCLE
       rho_g = MAX(rho_pol_norm(g), 0.d0)
       IF (this%profile_operation /= '') THEN
          CALL this%interp_transport(rho_g, coeff(3), coeff(4), coeff(1), coeff(2), vpinch)
          DO eq = 1, 4
             IF (this%profile_operation == 'add') THEN
                diff_iso(eq,eq,g) = diff_iso(eq,eq,g) + coeff(eq)
                diff_ani(eq,eq,g) = diff_ani(eq,eq,g) + coeff(eq)
             ELSE
                diff_iso(eq,eq,g) = coeff(eq)
                diff_ani(eq,eq,g) = coeff(eq)
             ENDIF
          ENDDO
          CYCLE
       ENDIF
       w = tm1d_blend_weight(this, rho_g)
       IF (w <= 0.d0) CYCLE

       CALL this%interp_transport(rho_g, chi_i, chi_e, d, nu_mom, vpinch)

       d = MAX(d, this%config%diff_n_min)
       nu_mom = MAX(nu_mom, this%config%diff_u_min)
       chi_i = MAX(chi_i, this%config%diff_e_min)
       chi_e = MAX(chi_e, this%config%diff_ee_min)

       diff_iso(1, 1, g) = diff_iso(1, 1, g) + w*(d - diff_iso(1, 1, g))
       diff_iso(2, 2, g) = diff_iso(2, 2, g) + w*(nu_mom - diff_iso(2, 2, g))
       diff_iso(3, 3, g) = diff_iso(3, 3, g) + w*(chi_i - diff_iso(3, 3, g))
       diff_iso(4, 4, g) = diff_iso(4, 4, g) + w*(chi_e - diff_iso(4, 4, g))

       diff_ani(1, 1, g) = diff_ani(1, 1, g) + w*(d - diff_ani(1, 1, g))
       diff_ani(2, 2, g) = diff_ani(2, 2, g) + w*(nu_mom - diff_ani(2, 2, g))
       diff_ani(3, 3, g) = diff_ani(3, 3, g) + w*(chi_i - diff_ani(3, 3, g))
       diff_ani(4, 4, g) = diff_ani(4, 4, g) + w*(chi_e - diff_ani(4, 4, g))
    END DO

  END SUBROUTINE tm1d_apply_background_diffusion

  SUBROUTINE tm1d_apply_transport_band(this, rho_pol_norm, diff_iso, diff_ani, region)
    CLASS(transport_model_1d_t), INTENT(IN) :: this
    REAL*8, INTENT(IN) :: rho_pol_norm(:)
    REAL*8, INTENT(INOUT) :: diff_iso(:, :, :), diff_ani(:, :, :)
    INTEGER, INTENT(IN) :: region(:)
    INTEGER :: g, equation
    REAL*8 :: band_start, plateau_start, plateau_end, band_end, w, coefficient

    IF (.NOT. ANY(this%config%band_enabled)) RETURN
    CALL this%band_edges(band_start, plateau_start, plateau_end, band_end)
    DO g = 1, SIZE(rho_pol_norm)
       SELECT CASE (region(g))
       CASE (magnetic_region_core, magnetic_region_main_sol, magnetic_region_private_flux)
          w = smoothstep01((rho_pol_norm(g)-band_start)/(plateau_start-band_start)) * &
               smoothstep01((band_end-rho_pol_norm(g))/(band_end-plateau_end))
       CASE DEFAULT
          CYCLE
       END SELECT
       IF (w <= 0.d0) CYCLE
       DO equation = 1, 4
          IF (.NOT. this%config%band_enabled(equation)) CYCLE
          coefficient = (1.d0-w)*diff_ani(equation,equation,g) + w*this%config%band_diff(equation)
          IF (coefficient == diff_ani(equation,equation,g)) CYCLE
          ! Preserve the residual isotropic contribution, including at W=1.
          diff_iso(equation,equation,g) = &
               (diff_iso(equation,equation,g)-diff_ani(equation,equation,g)) + coefficient
          diff_ani(equation,equation,g) = coefficient
       ENDDO
    ENDDO
  END SUBROUTINE tm1d_apply_transport_band

  SUBROUTINE tm1d_apply_far_sol_minimum(this, rho_pol_norm, diff_iso, diff_ani, region)
    CLASS(transport_model_1d_t), INTENT(IN) :: this
    REAL*8, INTENT(IN) :: rho_pol_norm(:)
    REAL*8, INTENT(INOUT) :: diff_iso(:, :, :), diff_ani(:, :, :)
    INTEGER, INTENT(IN) :: region(:)
    INTEGER :: g, equation
    REAL*8 :: sol_start, sol_end, pfr_start, pfr_end, w, coefficient

    IF (.NOT. ANY(this%config%far_sol_min > 0.d0)) RETURN
    CALL this%far_sol_edges(sol_start, sol_end, pfr_start, pfr_end)
    DO g = 1, SIZE(rho_pol_norm)
       SELECT CASE (region(g))
       CASE (magnetic_region_main_sol)
          w = smoothstep01((rho_pol_norm(g)-sol_start)/(sol_end-sol_start))
       CASE (magnetic_region_private_flux)
          w = smoothstep01((rho_pol_norm(g)-pfr_start)/(pfr_end-pfr_start))
       CASE DEFAULT
          CYCLE
       END SELECT
       IF (w <= 0.d0) CYCLE
       DO equation = 1, 4
          IF (this%config%far_sol_min(equation) <= 0.d0 .OR. &
               this%config%far_sol_min(equation) <= diff_ani(equation,equation,g)) CYCLE
          coefficient = diff_ani(equation,equation,g) + &
               w*(this%config%far_sol_min(equation)-diff_ani(equation,equation,g))
          diff_iso(equation,equation,g) = &
               (diff_iso(equation,equation,g)-diff_ani(equation,equation,g)) + coefficient
          diff_ani(equation,equation,g) = coefficient
       ENDDO
    ENDDO
  END SUBROUTINE tm1d_apply_far_sol_minimum

  MODULE SUBROUTINE tm1d_compute_1D_pinch_matrix(this, b, rho, APinch, &
       region, outward_normal)
    CLASS(transport_model_1d_t), INTENT(IN) :: this
    REAL*8, INTENT(IN) :: b(:), rho
    REAL*8, INTENT(OUT) :: APinch(:,:)
    INTEGER, INTENT(IN) :: region
    REAL*8, INTENT(IN) :: outward_normal(:)
    REAL*8 :: vpinch, velocity(2), pinch_weight
    REAL*8 :: chi_i, chi_e, d, nu_mom
    INTEGER :: equation

    APinch = 0.d0
    IF (this%profile_operation /= '') RETURN
    IF (.NOT. this%is_initialized) RETURN
    IF (.NOT. tm1d_region_is_included(&
         this%config%transport_region_policy, region)) RETURN

    pinch_weight = tm1d_pinch_window(this, rho)
    IF (pinch_weight <= model_tol) RETURN

    CALL this%interp_transport(rho, chi_i, chi_e, d, nu_mom, vpinch)
    vpinch = pinch_weight*vpinch
    IF (ABS(vpinch) <= model_tol) RETURN

    CALL tm1d_build_pinch_velocity(vpinch, &
         this%config%transport_region_policy, b, outward_normal, velocity)
    DO equation = 1, SIZE(this%config%pinch_enabled)
       IF (this%config%pinch_enabled(equation)) APinch(equation,1:2) = velocity
    ENDDO
  END SUBROUTINE tm1d_compute_1D_pinch_matrix

END SUBMODULE transport_models_1d_runtime

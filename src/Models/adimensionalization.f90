!**********************************
! project: MHDG
! file: adimensionalization.f90
! date: 21/04/2020
! Adimensionalization of the inputs
!**********************************
MODULE adimensionalization_module
  IMPLICIT NONE
  PRIVATE
  PUBLIC :: adimensionalization
  REAL*8, PARAMETER, PUBLIC :: coulomb_logarithm = 15.d0
  REAL*8, PARAMETER, PUBLIC :: ion_mass_si = 3.35d-27
  REAL*8, PARAMETER, PUBLIC :: electron_mass_si = 9.109d-31

CONTAINS

SUBROUTINE adimensionalization()
  USE globals
  USE MPI_OMP, only: MPIvar
  IMPLICIT NONE

  ! Parameters
  REAL*8, PARAMETER :: mi = ion_mass_si      ! Ionic mass [kg]
  REAL*8, PARAMETER :: me = electron_mass_si ! Electronic mass [kg]
  REAL*8, PARAMETER :: e = 1.60217662e-19    ! Electron charge [C]
  REAL*8, PARAMETER :: kB = 1.38064852e-23   ! Boltzmann constant [m^2*kg*s^-2*K^-1]
  REAL*8, PARAMETER :: eps0 = 8.85e-12       ! Permittivity of free space [F/m]
#ifdef TEMPERATURE
  ! Parallel resistivity [ohm m] at Te = 1 eV and Zeff = 1.
  REAL*8, PARAMETER :: eta_1ev = 0.51d0*SQRT(me*e)*coulomb_logarithm/(3.d0*(2.d0*pi)**1.5d0*eps0**2)
#endif

  ! Reference values
  REAL*8, PARAMETER :: L0 = 1.901e-3         ! Length scale [m]
  REAL*8, PARAMETER :: t0 = 1.374e-07        ! Time scale [s]
  ! *** Temperature scale [eV]. It corresponds to the background temperature
  REAL*8           :: Tev                    ! Temperature scale [eV].

  REAL*8, PARAMETER :: n0 = 1e19             ! Reference density [m^-3]

  ! Derived reference values
  REAL*8           :: u0                     ! Reference speed [m*s^-1]
  REAL*8           :: B0                     ! Reference magnetic field [kg*C^-1*s^-1]
  REAL*8           :: phi0                   ! Reference electric potential [kg*m^2*C^-1*s^-2]
  REAL*8           :: W0                     ! Reference vorticity [kg^-1*C]
  REAL*8           :: J0                     ! Reference current density [C*s^-1*m^-2]
  REAL*8           :: D0                     ! Reference diffusion [m^2*s^-1]

  ! Values from Stengby
  REAL*8, PARAMETER :: k0 = 2000             ! Stengby

  ! Other reals
  REAL*8           :: k_star, coef, tau_ie
  INTEGER :: tag

  ! Set the reference temperature to the background one
#ifdef TEMPERATURE
  Tev = 50
#else
  Tev = phys%Tbg
#endif

  ! Initialize simpar to adimensional case
  simpar%refval_mass = 1.
  simpar%refval_charge = 1.
  simpar%refval_length = 1.
  simpar%refval_time = 1.
  simpar%refval_temperature = 1.
  simpar%refval_density = 1.
  simpar%refval_neutral = 1.
#ifdef KEQUATION
  simpar%refval_k = 1.
#endif
  simpar%refval_speed = 1.
  simpar%refval_potential = 1.
  simpar%refval_vorticity = 1.
  simpar%refval_magfield = 1.
  simpar%refval_current = 1.
  simpar%refval_diffusion = 1.
  simpar%refval_momentum = 1.
  simpar%refval_specpress = 1.
  simpar%refval_specenergy = 1.
  simpar%refval_specenergydens = 1.
  simpar%refval_length_dimensions = '-'
  simpar%refval_time_dimensions = '-'
  simpar%refval_temperature_dimensions = '-'
  simpar%refval_density_dimensions = '-'
  simpar%refval_neutral_dimensions = '-'
#ifdef KEQUATION
  simpar%refval_k_dimensions = '-'
#endif
  simpar%refval_speed_dimensions = '-'
  simpar%refval_potential_dimensions = '-'
  simpar%refval_vorticity_dimensions = '-'
  simpar%refval_magfield_dimensions = '-'
  simpar%refval_current_dimensions = '-'
  simpar%refval_diffusion_dimensions = '-'
  simpar%refval_momentum_dimensions = '-'
  simpar%refval_specpress_dimensions = '-'
  simpar%refval_specenergy_dimensions = '-'
  simpar%refval_specenergydens_dimensions = '-'

  ! Some scaling coefficients
  phys%lscale = 1.
  phys%B0 = 1.
  phys%dfcoef = 1.
  phys%c1 = 1.
  phys%c2 = 1.
  phys%dexbcoef = 1.
  ! Retain the old metadata value for unscaled tests and isothermal models.
  phys%Pohmic = 4.8d-14

  IF (ALLOCATED(phys%gaussian_sources)) DEALLOCATE(phys%gaussian_sources)
  IF (switch%testcase < 10) THEN
     IF (MPIvar%glob_id .EQ. 0) THEN
      WRITE (6, *) "No adimensionalization needed"
    ENDIF
    RETURN
  ELSE
    phys%Mref = 1.
  ENDIF
  IF (MPIvar%glob_id .EQ. 0) THEN
    WRITE (6, *) "Adimensionalizing input values"
  ENDIF
  ! Computing derived reference values
  u0 = L0/t0
  D0 = L0**2/t0
  W0 = e/mi
  B0 = (W0*t0)**(-1)
  phi0 = u0**2/W0
  J0 = mi*W0/t0/L0**2

  ! Reference values stored in phys
  phys%lscale = L0
  phys%B0 = B0
  !
  ! Adimesional isothermal compressibility coefficient
  phys%a = 2*Tev*e/mi/(L0/t0)**2

  ! Adimensional non-isothermal compressibility coefficient
  phys%Mref = Tev*e/(mi*u0**2) !(0.5*phys%a)

  ! Constants for vorticity (Mref = C2/C1)
  phys%c1 = 1/(n0*t0*mi*W0**2)
  phys%c2 = Tev*t0/(L0**2*n0*mi*W0)

  ! Parallel temperature diffusion coefficient for non-isothermal model
  ! tau_ie = mi/me*2.4/3.*1e10*Tev**(0.5)*u0**2/n0/t0
  k_star = t0**3*Tev**(7./2.)/(n0*L0**4)*k0/mi
  coef = 3*sqrt2/e**4/12.*eps0**2*pi**1.5*mi/me*SQRT(me)*e**1.5
  !tau_ie = mi/me*2.4/3.*1e10*sqrt(Tev)*u0**2/n0/t0
  !tau_ie =(12./15.)*(kB/e)*2./3.*sqrt(Tev)*mi*u0**2/(n0*t0*kB)
  tau_ie = -(12.d0/coulomb_logarithm)*(kB/e)*2./3.*coef*SQRT(Tev)*mi*u0**2/(n0*t0*kB)
  !   tau_ie = 2./3.*coef*Tev**(0.5)*u0**2/n0/t0*mi/k0
  phys%diff_pari = k_star/33.333333333333336
  phys%diff_pare = k_star

  ! Temperature exchange characteristic time
  phys%tie = tau_ie

  ! Diffusion coefficients
  phys%diff_n = phys%diff_n/D0
  phys%diff_u = phys%diff_u/D0
  phys%diff_e = phys%diff_e/D0
  phys%diff_ee = phys%diff_ee/D0
  phys%diff_vort = phys%diff_vort/D0
  phys%diff_pot = phys%diff_pot/D0
  phys%diff_nn = phys%diff_nn/D0
  phys%diff_nn_min = phys%diff_nn_min/D0
  phys%neutralp_ti_supp = phys%neutralp_ti_supp/Tev
  phys%neutral_flux_limiter_tn = phys%neutral_flux_limiter_tn/Tev
  phys%neutral_flux_limiter_eps = phys%neutral_flux_limiter_eps/(L0*n0/t0)
  phys%neutral_flux_limiter_fs_flux_min = phys%neutral_flux_limiter_fs_flux_min/(L0*n0/t0)
#ifdef KEQUATION
  phys%diff_k_max = phys%diff_k_max/D0
  phys%diff_k_min = phys%diff_k_min/D0
  ! k limit
  phys%k_max = phys%k_max/u0**2
#endif
  ! additional heating coefficients
#ifdef TEMPERATURE
  ! Jtor stays in A/m^2. Normalize eta*Jtor^2 by the energy source scale
  ! n0*mi*u0^2/t0. The source applies Zeff and (Te/Tev)^(-3/2) locally.
  phys%Pohmic = eta_1ev*t0/(n0*mi*u0**2*Tev**1.5d0)
#endif
  phys%heating_power = phys%heating_power*t0/n0/mi/u0**2/L0**3
  phys%heating_dr    = phys%heating_dr/L0
  phys%heating_dz    = phys%heating_dz/L0
  phys%heating_sigmar    = phys%heating_sigmar/L0
  phys%heating_sigmaz    = phys%heating_sigmaz/L0

  ! Convert nominal full-torus strengths and 1/e widths once.
  IF (ALLOCATED(input%gaussian_sources)) THEN
     phys%gaussian_sources = input%gaussian_sources
     ASSOCIATE (s => phys%gaussian_sources)
       s%dr = s%dr/L0
       s%dz = s%dz/L0
       s%r_center = s%r_center/L0
       s%z_center = s%z_center/L0
       s%sigmar = s%sigmar/L0
       s%sigmaz = s%sigmaz/L0
       s%particle_rate = s%particle_rate*t0/(n0*L0**3)
       s%neutral_particle_rate = s%neutral_particle_rate*t0/(n0*L0**3)
       s%parallel_force = s%parallel_force*t0/(mi*u0*n0*L0**3)
       s%neutral_parallel_force = s%neutral_parallel_force*t0/(mi*u0*n0*L0**3)
       s%ion_power = s%ion_power*t0/(mi*u0**2*n0*L0**3)
       s%electron_power = s%electron_power*t0/(mi*u0**2*n0*L0**3)
     END ASSOCIATE
  ENDIF

  ! Curvature drift coefficient
  phys%dfcoef = 2*Tev*t0/(L0**2*B0)
  phys%dexbcoef = phi0/B0*t0/L0**2

  ! flux limiter max temperatures
  phys%T_fluxlim_maxi = phys%T_fluxlim_maxi/Tev
  phys%T_fluxlim_maxe = phys%T_fluxlim_maxe/Tev

  ! Store reference values
  simpar%refval_mass = mi
  simpar%refval_charge = e
  simpar%refval_length = L0
  simpar%refval_time = t0
  simpar%refval_temperature = Tev
  simpar%refval_density = n0
  simpar%refval_neutral = n0
#ifdef KEQUATION
  simpar%refval_k = u0**2
#endif
  simpar%refval_speed = u0
  simpar%refval_potential = phi0
  simpar%refval_vorticity = W0
  simpar%refval_magfield = B0
  simpar%refval_current = J0
  simpar%refval_diffusion = D0
  simpar%refval_momentum = L0*n0/t0
  simpar%refval_specpress = Tev*n0/mi*e
  simpar%refval_specenergy = u0**2
  simpar%refval_specenergydens = u0**2*n0
  simpar%refval_length_dimensions = 'm'
  simpar%refval_time_dimensions = 's'
  simpar%refval_temperature_dimensions = 'eV'
  simpar%refval_mass_dimensions = 'kg'
  simpar%refval_density_dimensions = 'm^-3'
  simpar%refval_speed_dimensions = 'm*s^-1'
  simpar%refval_potential_dimensions = 'kg*m^2*A^-1*s^-3'
  simpar%refval_vorticity_dimensions = 'kg^-1*A*s'
  simpar%refval_magfield_dimensions = 'kg*A^-1*s^-2'
  simpar%refval_current_dimensions = 'A*m^-2'
  simpar%refval_diffusion_dimensions = 'm^2*s^-1'
  simpar%refval_momentum_dimensions = 'm^-2*s^-1'
  simpar%refval_specpress_dimensions = 'm^-1*s^-2'
  simpar%refval_specenergy_dimensions = 'm^2*s^-2'
#ifdef KEQUATION
  simpar%refval_k_dimensions = 'm^2*s^-2'
#endif
  simpar%refval_specenergydens_dimensions = 'm^-1*s^-2'

  CALL normalize_prescribed_state(phys%initial_state)
  DO tag = 1, SIZE(phys%weak_boundary_state)
     CALL normalize_prescribed_state(phys%weak_boundary_state(tag))
  END DO

  IF (time%units == 'seconds') THEN
     time%dt0 = time%dt0/t0
     time%dt_min = time%dt_min/t0
     time%dt_max = time%dt_max/t0
     time%t_start = time%t_start/t0
     time%t_final = time%t_final/t0
  ENDIF

CONTAINS

  SUBROUTINE normalize_prescribed_state(state)
    TYPE(Prescribed_state), INTENT(INOUT) :: state
    IF (.NOT. state%active) RETURN
    IF (state%density == 0.d0) state%density = n0
    state%density = state%density/n0
    state%parallel_velocity = state%parallel_velocity/u0
#ifdef TEMPERATURE
    ! The legacy constant state uses specific energies of 18 at zero flow.
    IF (state%ion_temperature == 0.d0) state%ion_temperature = 12.d0*Tev/phys%Mref
    IF (state%electron_temperature == 0.d0) state%electron_temperature = 12.d0*Tev/phys%Mref
    state%ion_temperature = state%ion_temperature/Tev
    state%electron_temperature = state%electron_temperature/Tev
#endif
#ifdef NEUTRAL
    IF (state%neutral_density < 0.d0) THEN
#if defined(NEUTRALGAMMA) || (defined(TEMPERATURE) && !defined(TOR3D))
       state%neutral_density = 1.d-8*n0
#else
       state%neutral_density = 0.d0
#endif
    ENDIF
    state%neutral_density = state%neutral_density/n0
#endif
#ifdef NEUTRALGAMMA
    state%neutral_parallel_flux = state%neutral_parallel_flux/(n0*u0)
#endif
#ifdef KEQUATION
    IF (state%k < 0.d0) state%k = 1.8d-5*u0**2
    state%k = state%k/u0**2
#endif
  END SUBROUTINE normalize_prescribed_state
END SUBROUTINE adimensionalization

END MODULE adimensionalization_module

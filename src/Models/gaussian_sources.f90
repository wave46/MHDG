! Toroidally uniform Gaussian volume sources.
MODULE gaussian_sources
  USE globals, ONLY: phys, switch, geom, PI, Gaussian_source
  IMPLICIT NONE
  PRIVATE
  PUBLIC :: Gaussian_profile, prepare_gaussian_sources, add_gaussian_sources

  TYPE Gaussian_profile
     REAL*8 :: rc, zc, sigmar, sigmaz
     REAL*8, ALLOCATABLE :: amplitude(:) ! Peak source in each conservative equation
  END TYPE Gaussian_profile

CONTAINS

  SUBROUTINE prepare_gaussian_sources(profiles)
    ! Recompute the centres and peak values once per assembly, before OpenMP.
    ! A moving axis changes both the source location and its toroidal volume.
    TYPE(Gaussian_profile), ALLOCATABLE, INTENT(OUT) :: profiles(:)
    INTEGER :: n, s
#ifdef TEMPERATURE
    LOGICAL :: legacy
#endif

    n = 0
    IF (ALLOCATED(phys%gaussian_sources)) n = SIZE(phys%gaussian_sources)
#ifdef TEMPERATURE
    legacy = switch%testcase >= 50 .AND. switch%testcase <= 59 .AND. phys%heating_power > 0.d0
    IF (legacy) n = n + 1
#endif
    IF (n == 0) RETURN
    ALLOCATE(profiles(n))
#ifdef TEMPERATURE
    ! Keep PHYS_LST heating separate in the saved metadata and apply it once.
    IF (legacy) THEN
       CALL set_profile(profiles(n), Gaussian_source(dr=phys%heating_dr, dz=phys%heating_dz, &
            sigmar=phys%heating_sigmar, sigmaz=phys%heating_sigmaz, &
            ion_power=phys%heating_ion_fraction*phys%heating_power, &
            electron_power=(1.d0-phys%heating_ion_fraction)*phys%heating_power))
       ! Preserve the historical small-amplitude cutoff for heating_power only.
       IF (SUM(profiles(n)%amplitude) <= 1.d-10) profiles(n)%amplitude = 0.d0
       n = n - 1
    ENDIF
#endif
    DO s = 1, n
       CALL set_profile(profiles(s), phys%gaussian_sources(s))
    END DO
  END SUBROUTINE prepare_gaussian_sources

  SUBROUTINE set_profile(p, source)
    TYPE(Gaussian_profile), INTENT(OUT) :: p
    TYPE(Gaussian_source), INTENT(IN) :: source

    IF (source%r_center > 0.d0) THEN
       p%rc = source%r_center
       p%zc = source%z_center
    ELSEIF (switch%testcase >= 60 .AND. switch%testcase <= 69) THEN
       ! The analytical circular field is centred at (R0, 0) in metres.
       p%rc = geom%R0/phys%lscale + source%dr
       p%zc = source%dz
    ELSE
       p%rc = phys%r_axis + source%dr
       p%zc = phys%z_axis + source%dz
    ENDIF
    IF (p%rc <= 0.d0) ERROR STOP 'Gaussian source requires a positive radial centre'
    p%sigmar = source%sigmar
    p%sigmaz = source%sigmaz
    ALLOCATE(p%amplitude(phys%neq), SOURCE=0.d0)
    p%amplitude(1) = source%particle_rate
    p%amplitude(2) = source%parallel_force
#ifdef TEMPERATURE
    p%amplitude(3) = source%ion_power
    p%amplitude(4) = source%electron_power
#endif
#ifdef NEUTRAL
    p%amplitude(phys%idx_rhon_eq) = source%neutral_particle_rate
#endif
#ifdef NEUTRALGAMMA
    p%amplitude(phys%idx_gamman_eq) = source%neutral_parallel_force
#endif
    ! As in legacy heating, Q is the nominal full-torus integral of the
    ! unbounded Gaussian. The poloidal integral is pi*sigmar*sigmaz and
    ! the toroidal circumference at the centre is 2*pi*rc. Deliberately
    ! do not redistribute tails lost to the wall or the three-width cutoff.
    ! A mesh change alone must not rescale the local source density.
    p%amplitude = p%amplitude/(2.d0*PI**2*p%rc*p%sigmar*p%sigmaz)
  END SUBROUTINE set_profile

  SUBROUTINE add_gaussian_sources(profiles, xy, force)
    TYPE(Gaussian_profile), INTENT(IN) :: profiles(:)
    REAL*8, INTENT(IN) :: xy(:,:)
    REAL*8, INTENT(INOUT) :: force(:,:)
    REAL*8 :: r, z, shape
    INTEGER :: s, g, i, npol

    npol = SIZE(xy,1)
    DO s = 1, SIZE(profiles)
       ASSOCIATE (p => profiles(s))
         DO g = 1, npol
            r = xy(g,1) - p%rc
            z = xy(g,2) - p%zc
            IF (ABS(r) >= 3.d0*p%sigmar .OR. ABS(z) >= 3.d0*p%sigmaz) CYCLE
            shape = EXP(-(r/p%sigmar)**2 - (z/p%sigmaz)**2)
            ! The 3D quadrature integrates this same profile over the sector.
            DO i = g, SIZE(force,1), npol
               force(i,:) = force(i,:) + p%amplitude*shape
            END DO
         END DO
       END ASSOCIATE
    END DO
  END SUBROUTINE add_gaussian_sources
END MODULE gaussian_sources

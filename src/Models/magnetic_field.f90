!*****************************************
! project: MHDG
! file: magnetic_field.f90
! date: 06/04/2020
! Definition of the magnetic field
! The magnetic field is defined at the mesh
! nodes
!*****************************************

MODULE magnetic_field
  USE, INTRINSIC :: ieee_arithmetic, ONLY: ieee_is_finite
  USE adaptivity_field, ONLY: retain_repair_field,clear_repair_field
  USE input_files, ONLY: resolve_input_filename, numbered_stem, numbered_filename, last_numbered_frame
  USE rectangular_series_io, ONLY: locate_series_time, rectangular_series_t
  USE equilibrium_series, ONLY: equilibrium_series_t, equilibrium_sample_t
  USE prec_const
  USE flux_surface_geometry, ONLY: core_surface_geometry
  USE globals
  USE MPI_OMP
  USE HDF5_io_module
  USE HDF5
  USE interpolation
  USE magnetic_topology, ONLY: topology_limited, topology_lower_single_null, &
       magnetic_region_core, grid_inside_boundary
  USE magnetic_geometry_state, ONLY: magnetic_equilibrium, &
       magnetic_geometry_cache, poloidal_field_fit, &
       fit_poloidal_field_scale, poloidal_field_fit_t, &
       resolve_flux_coefficients, fit_toroidal_current_scale, &
       reset_magnetic_geometry_state, &
       compare_restart_geometry, &
       evaluate_flux_derived_toroidal_current, &
       toroidal_current_from_flux, &
       toroidal_current_comparison, &
       field_alpha_plus_one, field_alpha_minus_one, &
       field_alpha_plus_inverse_two_pi, field_alpha_minus_inverse_two_pi
  IMPLICIT NONE
  PRIVATE :: core_surface_geometry
  PRIVATE :: identify_equilibrium_grid
#ifdef TOR3D
  PRIVATE :: load_3d_field_grid, open_3d_field_input, read_3d_field_nodes
  PRIVATE :: read_3d_frame_grid, read_3d_grid_coordinates, sample_toroidal_plane
  PRIVATE :: toroidal_plane_interval, check_3d_grid_axes, check_3d_field_shape
  CHARACTER(LEN=6), PARAMETER, PRIVATE :: field_3d_datasets(4) = ['Br3D  ', 'Bz3D  ', 'Bphi3D', 'flux3D']
  CHARACTER(LEN=16), PARAMETER, PRIVATE :: field_3d_series_datasets(4) = &
       [CHARACTER(LEN=16) :: 'equilibrium/Br', 'equilibrium/Bz', 'equilibrium/Bphi', 'equilibrium/psi']
  TYPE(rectangular_series_t), SAVE, PRIVATE :: field_3d_series
  REAL(float), ALLOCATABLE, SAVE, PRIVATE :: field_3d_phi(:), field_3d_r(:), field_3d_z(:)
  CHARACTER(LEN=1000), SAVE, PRIVATE :: field_3d_stem = ''
#endif

  REAL*8, PARAMETER :: field_fit_accepted_rms = 0.10d0
  REAL*8, PARAMETER :: field_fit_fatal_rms = 0.25d0
  REAL*8, PARAMETER :: field_alpha_canonical_warning = 0.10d0
  REAL*8, PARAMETER :: jtor_comparison_warning = 0.25d0
  REAL*8, PARAMETER :: stored_jtor_outside_core_warning = 0.01d0
  TYPE(equilibrium_series_t), SAVE, PRIVATE :: equilibrium_input
  REAL(float), ALLOCATABLE, SAVE, PRIVATE :: equilibrium_times(:)
  LOGICAL, SAVE, PRIVATE :: equilibrium_input_open = .FALSE.
  LOGICAL, SAVE, PRIVATE :: equilibrium_grid_identified = .FALSE., field_grid_3d = .FALSE.
  LOGICAL, SAVE, PRIVATE :: field_3d_trajectory = .FALSE.
  TYPE, PRIVATE :: control_curve_t
     CHARACTER(LEN=1000) :: path = ''
     REAL(float), ALLOCATABLE :: times(:), values(:)
     REAL(float) :: chord(4) = 0, phi = 0
  END TYPE control_curve_t
  TYPE(control_curve_t), SAVE, PRIVATE :: puff_curve, density_curve, xpr_curve, impurity_curve, zeff_curve
CONTAINS

  SUBROUTINE open_magnetic_input()
    INTEGER :: ierr
    CHARACTER(LEN=1000) :: filename, current_path, message

    IF (equilibrium_input_open) RETURN
    filename = equilibrium_input_filename(input%field_path, 0)
    CALL equilibrium_input%open(filename, ierr, message)
    CALL abort_on_equilibrium_error(ierr, message)
    current_path = ''
    IF (switch%ohmicsrc) current_path = input%jtor_path
    IF (equilibrium_input%is_trajectory()) THEN
       IF (LEN_TRIM(current_path) > 0) &
            CALL abort_on_equilibrium_error(-1, 'Trajectory Jtor is embedded; leave jtor_path empty')
    ELSE
       CALL configure_legacy_equilibrium_input(filename, current_path, ierr, message)
       CALL abort_on_equilibrium_error(ierr, message)
    ENDIF
    CALL equilibrium_input%time_points(equilibrium_times)
    CALL configure_magnetic_clock()
    equilibrium_input_open = .TRUE.
    IF (MPIvar%glob_id == 0) WRITE(6,*) 'Equilibrium provider opened: ', TRIM(input%field_path)
  END SUBROUTINE open_magnetic_input

  SUBROUTINE configure_legacy_equilibrium_input(filename, current_path, ierr, message)
    CHARACTER(LEN=*), INTENT(IN) :: filename, current_path
    INTEGER, INTENT(OUT) :: ierr
    CHARACTER(LEN=*), INTENT(OUT) :: message
    INTEGER :: last_frame

    last_frame = 0
    IF (time%legacy_input) THEN
       IF (switch%ME) last_frame = time%nts
    ELSE
       last_frame = last_numbered_frame(filename)
    ENDIF
    ierr = 0
    message = ''
    IF (last_frame > 0) THEN
       IF (time%legacy_input) THEN
          CALL equilibrium_input%open_numbered(input%field_path, last_frame, ierr, message, current_path)
       ELSE
          CALL equilibrium_input%open_numbered(filename, last_frame, ierr, message, current_path)
       ENDIF
    ELSEIF (LEN_TRIM(current_path) > 0) THEN
       CALL equilibrium_input%open(filename, ierr, message, current_path)
    ENDIF
  END SUBROUTINE configure_legacy_equilibrium_input

  SUBROUTINE configure_magnetic_clock()
    INTEGER :: left, right, ierr
    REAL(float) :: actual_time, weight
    CHARACTER(LEN=256) :: message

    IF (.NOT. time%legacy_input) THEN
       switch%ME = SIZE(equilibrium_times) > 1
       IF (time%mode == 'prescribed' .AND. .NOT. switch%ME) &
            CALL abort_on_equilibrium_error(-1, 'Prescribed time mode requires multiple equilibrium frames')
       IF (.NOT. switch%ME) RETURN
       CALL locate_series_time(equilibrium_times, time%t*simpar%refval_time, &
            left, right, actual_time, weight, ierr, message)
       CALL abort_on_equilibrium_error(ierr, 'Initial equilibrium time: '//TRIM(message))
       CALL locate_series_time(equilibrium_times, time%t_final*simpar%refval_time, &
            left, right, actual_time, weight, ierr, message)
       CALL abort_on_equilibrium_error(ierr, 'Final equilibrium time: '//TRIM(message))
    ELSEIF (switch%ME) THEN
       IF (SIZE(equilibrium_times) < time%nts+1) &
            CALL abort_on_equilibrium_error(-1, 'ME input must cover initial frame 0000 through nts')
    ELSE
       IF (SIZE(equilibrium_times) /= 1) &
            CALL abort_on_equilibrium_error(-1, 'A multi-frame trajectory requires ME; use one frame for a fixed equilibrium')
    ENDIF
  END SUBROUTINE configure_magnetic_clock

  LOGICAL FUNCTION magnetic_field_is_time_dependent()
    IF (uses_equilibrium_grid()) CALL open_magnetic_input()
    IF (equilibrium_input_open) THEN
       magnetic_field_is_time_dependent = SIZE(equilibrium_times) > 1
    ELSE
       IF (.NOT. time%legacy_input .AND. switch%ME) &
            CALL abort_on_equilibrium_error(-1, 'Physical-time moving equilibrium requires rectangular-grid input')
       magnetic_field_is_time_dependent = switch%ME
    ENDIF
  END FUNCTION magnetic_field_is_time_dependent

  SUBROUTINE sample_magnetic_input(frame, sample)
    INTEGER, OPTIONAL, INTENT(IN) :: frame
    TYPE(equilibrium_sample_t), INTENT(OUT) :: sample
    INTEGER :: index, ierr
    REAL(float) :: target_time
    CHARACTER(LEN=1000) :: message

    CALL open_magnetic_input()
    target_time = time%t*simpar%refval_time
    IF (.NOT. time%legacy_input) THEN
       target_time = time%t_target*simpar%refval_time
    ELSEIF (switch%ME) THEN
       index = equilibrium_frame_index(frame)
       IF (index < 0 .OR. index >= SIZE(equilibrium_times)) &
            CALL abort_on_equilibrium_error(-1, 'Requested equilibrium frame is outside input coverage')
       target_time = equilibrium_times(index+1)
    ENDIF
    CALL equilibrium_input%sample_at(target_time, sample, ierr, message)
    CALL abort_on_equilibrium_error(ierr, message)
  END SUBROUTINE sample_magnetic_input

  SUBROUTINE magnetic_time_points(times)
    REAL(float), ALLOCATABLE, INTENT(OUT) :: times(:)
    INTEGER :: frame, ierr
    INTEGER(HID_T) :: file_id
    CHARACTER(LEN=1000) :: filename

    IF (uses_equilibrium_grid()) CALL open_magnetic_input()
    IF (equilibrium_input_open) THEN
       times = equilibrium_times
    ELSE
       ! Legacy nodal input has the same frame clock without a rectangular grid.
       IF (.NOT. ALLOCATED(equilibrium_times)) THEN
          ALLOCATE(equilibrium_times(time%nts+1))
          DO frame = 0, time%nts
             filename = equilibrium_input_filename(input%field_path, frame)
             CALL HDF5_open(filename, file_id, ierr)
             CALL abort_on_equilibrium_error(ierr, 'Cannot open magnetic frame clock: '//TRIM(filename))
             CALL HDF5_real_reading(file_id, equilibrium_times(frame+1), 'time', ierr)
             CALL HDF5_close(file_id)
             CALL abort_on_equilibrium_error(ierr, 'Cannot read magnetic frame clock: '//TRIM(filename))
          ENDDO
       ENDIF
       times = equilibrium_times
    ENDIF
  END SUBROUTINE magnetic_time_points

  SUBROUTINE magnetic_input_position(left, right, fraction)
    INTEGER, INTENT(OUT) :: left, right
    REAL(float), INTENT(OUT) :: fraction
    REAL(float) :: sampled_time
    INTEGER :: ierr
    CHARACTER(LEN=256) :: message

    left = -1
    right = -1
    fraction = 0
    ! Output must not open another equilibrium input, including for nodal cases.
    IF (.NOT. equilibrium_input_open) RETURN
    CALL locate_series_time(equilibrium_times, time%t*simpar%refval_time, &
         left, right, sampled_time, fraction, ierr, message)
    CALL abort_on_equilibrium_error(ierr, message)
    left = left-1
    right = right-1
  END SUBROUTINE magnetic_input_position

  SUBROUTINE abort_on_equilibrium_error(ierr, message)
    INTEGER, INTENT(IN) :: ierr
    CHARACTER(LEN=*), INTENT(IN) :: message
    IF (ierr == 0) RETURN
    IF (MPIvar%glob_id == 0) WRITE(6,*) 'Equilibrium input error: ', TRIM(message)
    STOP 1
  END SUBROUTINE abort_on_equilibrium_error

  SUBROUTINE close_magnetic_input()
    CALL clear_repair_field()
    CALL equilibrium_input%clear()
#ifdef TOR3D
    CALL field_3d_series%clear()
    IF (ALLOCATED(field_3d_phi)) DEALLOCATE(field_3d_phi, field_3d_r, field_3d_z)
    field_3d_stem = ''
#endif
    IF (ALLOCATED(equilibrium_times)) DEALLOCATE(equilibrium_times)
    equilibrium_input_open = .FALSE.
    equilibrium_grid_identified = .FALSE.
    field_grid_3d = .FALSE.
    field_3d_trajectory = .FALSE.
  END SUBROUTINE close_magnetic_input

  LOGICAL FUNCTION uses_equilibrium_grid()
    uses_equilibrium_grid = switch%testcase >= 50 .AND. switch%testcase <= 59 .AND. input%field_from_grid .AND. &
         .NOT. uses_3d_field_grid()
  END FUNCTION uses_equilibrium_grid

  LOGICAL FUNCTION uses_3d_field_grid()
    uses_3d_field_grid = field_grid_3d
  END FUNCTION uses_3d_field_grid

  SUBROUTINE identify_equilibrium_grid()
    CHARACTER(LEN=1000) :: filename
    INTEGER(HID_T) :: file_id
    INTEGER :: ierr
    LOGICAL :: has_field, has_flux, has_grid

    IF (equilibrium_grid_identified) RETURN
    IF (switch%testcase < 50 .OR. switch%testcase > 59 .OR. .NOT. input%field_from_grid) RETURN
    ! Identify the input at the same anchor used to open the equilibrium provider.
    filename = equilibrium_input_filename(input%field_path, 0)
    CALL HDF5_open(filename, file_id, ierr)
    CALL abort_on_equilibrium_error(ierr, 'Opening equilibrium grid '//TRIM(filename))
    CALL H5Lexists_f(file_id, 'Br3D', has_field, ierr)
    CALL abort_on_equilibrium_error(ierr, 'Checking the equilibrium field datasets')
    CALL H5Lexists_f(file_id, 'flux3D', has_flux, ierr)
    CALL abort_on_equilibrium_error(ierr, 'Checking the equilibrium flux datasets')
    CALL H5Lexists_f(file_id, 'grid', has_grid, ierr)
    CALL abort_on_equilibrium_error(ierr, 'Checking the equilibrium grid group')
    IF (has_grid) THEN
       CALL H5Lexists_f(file_id, 'grid/phi', field_3d_trajectory, ierr)
       CALL abort_on_equilibrium_error(ierr, 'Checking the 3D trajectory grid')
    ENDIF
    CALL HDF5_close(file_id)
    field_grid_3d = has_field .OR. has_flux .OR. field_3d_trajectory
    IF (.NOT. field_grid_3d .AND. input%field_dimensions(3) /= 0) &
         CALL abort_on_equilibrium_error(-1, 'A third field_dimensions entry requires a 3D grid in '//TRIM(filename))
    IF (field_grid_3d) THEN
#ifndef TOR3D
       CALL abort_on_equilibrium_error(-1, 'The 3D field grid requires a 3D build')
#endif
       IF (input%compute_from_flux) &
            CALL abort_on_equilibrium_error(-1, 'The 3D field grid requires compute_from_flux=F')
       IF (switch%ohmicsrc) &
            CALL abort_on_equilibrium_error(-1, 'Ohmic heating and diffusion scaled by current require equilibrium current data')
       IF (switch%ME .AND. switch%steady) &
            CALL abort_on_equilibrium_error(-1, 'Moving 3D fields require steady=F')
       IF (phys%initial_flux_gaussian_width > 0.d0 .OR. phys%heating_power > 0.d0 .OR. &
           switch%transport_1d .OR. switch%import_diffusion_1D) &
            CALL abort_on_equilibrium_error(-1, 'Flux Gaussian initialization, Gaussian heating and 1D profiles require surface data')
    ENDIF
    equilibrium_grid_identified = .TRUE.
  END SUBROUTINE identify_equilibrium_grid


  FUNCTION equilibrium_input_filename(path, frame) RESULT(filename)
    CHARACTER(LEN=*), INTENT(IN) :: path
    INTEGER, OPTIONAL, INTENT(IN) :: frame
    CHARACTER(LEN=1000) :: filename, candidate
    CHARACTER(LEN=32) :: number
    INTEGER :: ierr, n, index
    LOGICAL :: full_filename

    candidate = TRIM(ADJUSTL(path))
    n = LEN_TRIM(candidate)
    full_filename = .FALSE.
    IF (n >= 3) full_filename = candidate(n-2:n) == '.h5'
    index = 0
    IF (switch%ME) index = equilibrium_frame_index(frame)
    WRITE(number, '(I0)') index
    IF (switch%ME .AND. n > 8) THEN
       IF (candidate(n-7:n) == '_0000.h5') THEN
          candidate = candidate(:n-8)//'_'//REPEAT('0', MAX(0, 4-LEN_TRIM(number)))//TRIM(number)//'.h5'
       ENDIF
    ENDIF
    CALL resolve_input_filename(candidate, '.h5', filename, ierr)
    IF (ierr /= 0 .AND. .NOT. full_filename) THEN
       candidate = TRIM(ADJUSTL(path))//'_'//REPEAT('0', MAX(0, 4-LEN_TRIM(number)))//TRIM(number)//'.h5'
       CALL resolve_input_filename(candidate, '.h5', filename, ierr)
    ENDIF
    IF (ierr /= 0) THEN
       IF (MPIvar%glob_id == 0) WRITE(6,*) 'Equilibrium input file not found: ', TRIM(filename)
       STOP 1
    ENDIF
  END FUNCTION equilibrium_input_filename

  SUBROUTINE equilibrium_grid_dimensions(file_id, datasets, ip, jp)
    INTEGER(HID_T), INTENT(IN) :: file_id
    CHARACTER(LEN=*), INTENT(IN) :: datasets(:)
    INTEGER, INTENT(OUT) :: ip, jp
    INTEGER(HSIZE_T), ALLOCATABLE :: dimensions(:)
    INTEGER :: i, ierr

    DO i = 1, SIZE(datasets)
       CALL HDF5_dataset_shape(file_id, TRIM(datasets(i)), dimensions, ierr)
       IF (ierr /= 0) THEN
          IF (MPIvar%glob_id == 0) WRITE(6,*) 'Cannot read equilibrium dataset shape: ', TRIM(datasets(i))
          STOP 1
       ENDIF
       IF (SIZE(dimensions) /= 2) THEN
          IF (MPIvar%glob_id == 0) WRITE(6,*) 'Equilibrium dataset must be rank two: ', TRIM(datasets(i))
          STOP 1
       ENDIF
       IF (i == 1) THEN
          IF (ANY(dimensions < 2) .OR. ANY(dimensions > INT(HUGE(ip), HSIZE_T))) THEN
             IF (MPIvar%glob_id == 0) WRITE(6,*) 'Invalid equilibrium grid dimensions: ', dimensions
             STOP 1
          ENDIF
          ip = INT(dimensions(1))
          jp = INT(dimensions(2))
       ELSEIF (ANY(dimensions /= [INT(ip, HSIZE_T), INT(jp, HSIZE_T)])) THEN
          IF (MPIvar%glob_id == 0) WRITE(6,*) 'Equilibrium dataset shape differs from grid: ', TRIM(datasets(i))
          STOP 1
       ENDIF
    ENDDO
  END SUBROUTINE equilibrium_grid_dimensions

  !**********************************************
  ! Allocate storing space for the magnetic field
  !**********************************************
  SUBROUTINE initialize_magnetic_field
    INTEGER  :: nnodes
#ifdef TOR3D
    nnodes = Mesh%Nnodes*Mesh%Nnodes_toroidal
#else
    nnodes = Mesh%Nnodes
#endif
    ! Allocate storing space in phys
    ALLOCATE (phys%B(nnodes, 3))
    ALLOCATE (phys%magnetic_flux(nnodes))
    ALLOCATE (phys%magnetic_psi(nnodes))

    ALLOCATE (phys%omega(nnodes))
    ALLOCATE (phys%q_cyl(nnodes))

    IF (switch%ohmicsrc) THEN
       ALLOCATE (phys%Jtor(nnodes))
    END IF
    IF ((switch%RMP).OR.(switch%Ripple)) THEN
       ALLOCATE (phys%Bperturb(nnodes, 3))
    END IF
  END SUBROUTINE initialize_magnetic_field

  SUBROUTINE load_magnetic_field_Jtor(frame,startup_check)
    INTEGER, OPTIONAL, INTENT(IN) :: frame
    LOGICAL, OPTIONAL, INTENT(IN) :: startup_check
    CALL load_magnetic_field(frame,startup_check)
    IF (switch%ohmicsrc) CALL set_toroidal_current(frame)
    IF (uses_equilibrium_grid()) CALL report_equilibrium_ranges()
    IF (uses_3d_field_grid() .AND. utils%printint > 0) CALL report_equilibrium_ranges()
  ENDSUBROUTINE load_magnetic_field_Jtor

  SUBROUTINE report_equilibrium_ranges()
    REAL*8 :: local_min(4), local_max(4), global_min(4), global_max(4)
    INTEGER :: count
#ifdef PARALL
    INTEGER :: ierr
#endif

    count = 3
    local_min(:3) = MINVAL(phys%B, DIM=1)
    local_max(:3) = MAXVAL(phys%B, DIM=1)
    IF (switch%ohmicsrc) THEN
       count = 4
       local_min(4) = MINVAL(phys%Jtor)
       local_max(4) = MAXVAL(phys%Jtor)
    ENDIF
    ! Shared nodal copies do not affect extrema; no additive ghost contribution.
#ifdef PARALL
    CALL MPI_REDUCE(local_min, global_min, count, MPI_REAL8, MPI_MIN, 0, MPI_COMM_WORLD, ierr)
    CALL MPI_REDUCE(local_max, global_max, count, MPI_REAL8, MPI_MAX, 0, MPI_COMM_WORLD, ierr)
#else
    global_min(:count) = local_min(:count)
    global_max(:count) = local_max(:count)
#endif
    IF (MPIvar%glob_id /= 0) RETURN
    WRITE(6,'(A,2ES16.7)') ' Equilibrium Br min/max [T]: ', global_min(1), global_max(1)
    WRITE(6,'(A,2ES16.7)') ' Equilibrium Bz min/max [T]: ', global_min(2), global_max(2)
    WRITE(6,'(A,2ES16.7)') ' Equilibrium Bphi min/max [T]: ', global_min(3), global_max(3)
    IF (switch%ohmicsrc) &
         WRITE(6,'(A,2ES16.7)') ' Equilibrium Jtor min/max [A/m^2]: ', global_min(4), global_max(4)
  END SUBROUTINE report_equilibrium_ranges

  !**********************************************
  ! Load magnetic field in phys
  !**********************************************
  SUBROUTINE load_magnetic_field(frame,startup_check)
    INTEGER, OPTIONAL, INTENT(IN) :: frame
    LOGICAL, OPTIONAL, INTENT(IN) :: startup_check

    CALL reset_magnetic_geometry_state()
    phys%B = 0.
    phys%magnetic_flux = 0.
    phys%magnetic_psi = 0.

    phys%omega = 0.
    phys%q_cyl = 0.

    CALL identify_equilibrium_grid()
#ifdef TOR3D
#ifdef KEQUATION
    IF (.NOT. uses_equilibrium_grid() .OR. .NOT. switch%axisym .OR. switch%RMP .OR. switch%Ripple) &
         CALL abort_on_equilibrium_error(-1, &
         'The 3D k closure requires an unperturbed axisymmetric equilibrium grid for q_cyl')
#endif
    IF (uses_3d_field_grid()) THEN
       CALL load_3d_field_grid(frame)
    ELSE
#endif

    SELECT CASE (switch%testcase)
    CASE (1:49)
       ! Analytic definition of the magnetic field
       CALL load_magnetic_field_analytical

    CASE (50:59)
       ! Magnetic field loaded from file in a cartesian grid
       ! Interpolation is needed
       IF (input%field_from_grid) THEN
          CALL load_magnetic_field_grid(frame,startup_check)
       ELSE
          IF (MPIvar%glob_id == 0) THEN
             WRITE (6, *) 'WARNING: node-based equilibrium input has no PR03 topology cache; using stored magnetic data.'
          ENDIF
          CALL load_magnetic_field_nodes(frame)
       ENDIF

    CASE (60:69)

       ! Analytic definition of the magnetic field
       CALL load_magnetic_field_analytical

    CASE (70:79)
       ! Magnetic field loaded from file in the mesh nodes
       CALL load_magnetic_field_nodes(frame)

    END SELECT
#ifdef TOR3D
    ENDIF
    ! Magnetic perturbations
    ! RMP part testcase 60-69.
    ! We need to be here to have refElTor%Nodes1d, refElTor%coord1d and numer%ntor (for tdiv)
    IF ((switch%RMP).OR.(switch%Ripple)) THEN
       phys%Bperturb = 0.
       CALL addMagneticPerturbation()
    END IF
#endif
    ! Adimensionalization of the magnetic field
    !phys%B = phys%B/phys%B0
  END SUBROUTINE load_magnetic_field

  !***********************************************************************
  ! Magnetic field defined analytically
  !***********************************************************************
  SUBROUTINE load_magnetic_field_analytical
    REAL*8   :: x(Mesh%Nnodes), y(Mesh%Nnodes)  ! Coordinates in the plane
#ifdef TOR3D
    REAL*8      :: t(Mesh%Nnodes_toroidal), tt       ! Toroidal coordinates
    INTEGER*4   :: j, N1D
#endif
    REAL*8                  :: xc, yc, R0, q, r
    REAL*8                  :: xmax, xmin, ymax, ymin, xm, ym
    REAL*8                  :: xx, yy, B0, xr, yr
    INTEGER*4               :: i, ind, N2D

    x = Mesh%X(:, 1)
    y = Mesh%X(:, 2)
    N2d = SIZE(X, 1)
#ifdef TOR3D
    t = Mesh%toroidal
    N1d = SIZE(t, 1)
#endif
    xmax = Mesh%xmax
    xmin = Mesh%xmin
    ymax = Mesh%ymax
    ymin = Mesh%ymin
    xm = 0.5*(xmax + xmin)
    ym = 0.5*(ymax + ymin)

    xc = 0.
    yc = 0.
    DO i = 1, N2d
       xx = x(i)
       yy = y(i)
       ind = i
#ifdef TOR3D
       DO j = 1, N1d
          tt = t(j)
          ind = (j - 1)*N2d+i
#endif
          SELECT CASE (switch%testcase)
          CASE (1)
             IF (switch%axisym) THEN
                WRITE (6, *) "This is NOT an axisymmetric test case!"
                STOP
             END IF
             ! Cartesian case, circular field centered in [xm, ym] in the poloidal plane, Bt = 1
             phys%B(ind, 1) = (yy - yc)
             phys%B(ind, 2) = (-xx + xc)
             phys%B(ind, 3) = 1.

          CASE (2)
             IF (.NOT. switch%axisym) THEN
                WRITE (6, *) "This is an axisymmetric test case!"
                STOP
             END IF
             ! Axysimmetric case, circular field centered in [xm, ym] in the poloidal plane, Bt = 1
             phys%B(ind, 1) = (yy - ym)/xx
             phys%B(ind, 2) = (-xx + xm)/xx
             phys%B(ind, 3) = 1.

          CASE (5)
             IF (switch%axisym) THEN
                WRITE (6, *) "This is NOT an axisymmetric test case!"
                STOP
             END IF
             !
             phys%B(ind, 1) = 0.
             phys%B(ind, 2) = 0.
             phys%B(ind, 3) = 1.
          CASE (6:7)
             IF (.NOT.switch%axisym) THEN
                WRITE (6, *) "This is an axisymmetric test case!"
                STOP
             END IF
             ! Axysimmetric case
             phys%B(ind, 1) = 0.
             phys%B(ind, 2) = 0.
             phys%B(ind, 3) = 1.+xx
          CASE (50:59)
             WRITE (6, *) "Error in defineMagneticField: you should not be here!"
             STOP
          CASE (60:68)

             ! Circular case with limiter
             R0 = geom%R0
             q = geom%q
             B0 = 2!*0.1522
             xr = xx*phys%lscale
             yr = yy*phys%lscale

             r = SQRT((xr - R0)**2 + yr**2)
             phys%B(ind, 1) = -B0*yr/(xr*q*SQRT(1 - (r/R0)**2))
             phys%B(ind, 2) = B0*(xr - R0)/(xr*q*SQRT(1 - (r/R0)**2))
             phys%B(ind, 3) = B0*R0/xr
          CASE DEFAULT
             WRITE (6, *) "Error! Test case not valid"
             STOP
          END SELECT
#ifdef TOR3D
       END DO
#endif
    END DO

  END SUBROUTINE load_magnetic_field_analytical

  !***********************************************************************
  ! Magnetic field loaded by a hdf5 file in a cartesian grid
  !***********************************************************************
  SUBROUTINE load_magnetic_field_grid(frame,startup_check)
    INTEGER, OPTIONAL, INTENT(IN) :: frame
    LOGICAL, OPTIONAL, INTENT(IN) :: startup_check



    INTEGER                           :: i, ierr, ip, jp, ind, index
#ifdef TOR3D
    INTEGER                           :: j
#endif
    TYPE(equilibrium_sample_t) :: sample
    REAL*8, ALLOCATABLE :: flux2D(:,:), Br2D(:,:), Bz2D(:,:), Bphi2D(:,:)
    REAL*8, ALLOCATABLE, DIMENSION(:) :: xvec, yvec
    REAL*8, ALLOCATABLE, DIMENSION(:, :) :: Bphi_dx2D, Bphi_dy2D, Bphi_dxy2D
    REAL*8, ALLOCATABLE :: wall_coordinates(:, :)
    INTEGER, ALLOCATABLE :: wall_faces(:, :)
    LOGICAL, ALLOCATABLE :: fit_mask(:,:)
    REAL*8                            :: x, y
    REAL*8                            :: x_safe, dflux_dx, dflux_dy
    REAL*8                            :: Br, Bz, Bt, flux, psiSep
    CHARACTER(LEN=256) :: geometry_message, restart_message

    REAL*8                            :: q_cyl, omega,a
    REAL*8                            :: alpha
    LOGICAL                           :: retain_grid, restart_mismatch



    IF (utils%printint > 0) THEN
       IF(MPIvar%glob_id .EQ. 0) THEN
          WRITE (6, *) '*************************************************'
          WRITE (6, *) '*           LOADING MAGNETIC FIELD              *'
          WRITE (6, *) '*************************************************'
       ENDIF
    END IF

    CALL sample_magnetic_input(frame, sample)
    CALL equilibrium_input%grid(xvec, yvec)
    xvec = xvec/phys%lscale
    yvec = yvec/phys%lscale
    ip = SIZE(yvec)
    jp = SIZE(xvec)
    psiSep = sample%psi_sep
    CALL MOVE_ALLOC(sample%psi, flux2D)
    CALL MOVE_ALLOC(sample%br, Br2D)
    CALL MOVE_ALLOC(sample%bz, Bz2D)
    CALL MOVE_ALLOC(sample%bphi, Bphi2D)

    CALL magnetic_equilibrium%init(xvec, yvec, flux2D, ierr, geometry_message)
    IF (ierr /= 0) THEN
       IF (MPIvar%glob_id == 0) WRITE (6, *) 'Magnetic topology initialization failed: ', TRIM(geometry_message)
       STOP
    ENDIF
    IF (ALLOCATED(Br2D)) ALLOCATE(fit_mask(ip,jp))
    CALL collect_physical_wall(wall_coordinates, wall_faces, fit_mask)
    CALL magnetic_equilibrium%analyze(psiSep, wall_coordinates, wall_faces, &
         refElPol%coord1d, ierr, geometry_message)
    IF (ierr /= 0) THEN
       IF (MPIvar%glob_id == 0) WRITE (6, *) 'Magnetic topology analysis failed: ', TRIM(geometry_message)
       STOP
    ENDIF
    IF (.NOT. magnetic_equilibrium%lcfs_extrema_refined .AND. &
         MPIvar%glob_id == 0) THEN
       WRITE (6, *) &
            'WARNING: LCFS radial-extremum refinement did not converge; using sampled extrema.'
    ENDIF
    DEALLOCATE(wall_coordinates, wall_faces)

    phys%r_axis = magnetic_equilibrium%r_axis
    phys%z_axis = magnetic_equilibrium%z_axis
    phys%a_minor = magnetic_equilibrium%a_minor
    phys%Flux2Dmin = magnetic_equilibrium%psi_axis
    CALL compare_restart_geometry(phys%lscale, restart_mismatch, restart_message)
    IF (restart_mismatch .AND. MPIvar%glob_id == 0) THEN
       WRITE (6, *) 'WARNING: ', TRIM(restart_message)
    ENDIF

    ALLOCATE (Bphi_dx2D(ip, jp))
    ALLOCATE (Bphi_dy2D(ip, jp))
    ALLOCATE (Bphi_dxy2D(ip, jp))
    CALL build_bicubic_derivatives(ip, yvec, jp, xvec, Bphi2D, &
         Bphi_dx2D, Bphi_dy2D, Bphi_dxy2D)

    CALL magnetic_geometry_cache%build(magnetic_equilibrium, Mesh%X(:, 1:2), &
         Mesh%T, refElPol%N2D, refElPol%face_nodes, refElPol%N1D)
    IF (.NOT. magnetic_geometry_cache%is_initialized) THEN
       IF (MPIvar%glob_id == 0) WRITE (6, *) 'Magnetic topology cache initialization failed.'
       STOP
    ENDIF

    CALL configure_equilibrium_scales(fit_mask, Br2D, Bz2D, sample, frame, alpha)
    CALL report_field_fit(alpha, ALLOCATED(Br2D))
    IF (phys%core_heat_conduction_mode /= 'off') THEN
      IF (input%compute_from_flux) THEN
        CALL core_surface_geometry%build(magnetic_equilibrium,Bphi2D,Bphi_dx2D, &
             Bphi_dy2D,Bphi_dxy2D,alpha,simpar%refval_length)
      ELSE
        CALL core_surface_geometry%build(magnetic_equilibrium,Bphi2D,Bphi_dx2D, &
             Bphi_dy2D,Bphi_dxy2D,alpha,simpar%refval_length,Br2D,Bz2D)
      ENDIF
    ENDIF

    DO i = 1, Mesh%Nnodes
       x = Mesh%X(i, 1)
       y = Mesh%X(i, 2)
       CALL magnetic_equilibrium%evaluate_flux(x, y, flux, dflux_dx, dflux_dy)
       IF (input%compute_from_flux) THEN
          x_safe = MAX(ABS(x), 1.d-12)
          Br = -alpha*dflux_dy/x_safe/simpar%refval_length**2
          Bz =  alpha*dflux_dx/x_safe/simpar%refval_length**2
       ELSE
          Br = interpolate(ip, yvec, jp, xvec, Br2D, y, x, 1e-12)
          Bz = interpolate(ip, yvec, jp, xvec, Bz2D, y, x, 1e-12)
       ENDIF
       CALL eval_bicubic_value(ip, yvec, jp, xvec, Bphi2D, Bphi_dx2D, &
            Bphi_dy2D, Bphi_dxy2D, y, x, Bt)

       omega = simpar%refval_charge/simpar%refval_mass*SQRT(Br**2+Bz**2+Bt**2)*simpar%refval_time
       a = SQRT((x-phys%r_axis)**2+(y-phys%z_axis)**2)
       q_cyl = ABS(Bt)*a/SQRT(Br**2+Bz**2)/x
       IF(q_cyl>1.e4) q_cyl = 1.e4
       IF(q_cyl<1.) q_cyl = 1.


       ind = i
#ifdef TOR3D
       DO j = 1, Mesh%Nnodes_toroidal
          ind = (j - 1)*Mesh%Nnodes + i
#endif
          phys%B(ind, 1) = Br
          phys%B(ind, 2) = Bz
          phys%B(ind, 3) = Bt
          phys%magnetic_flux(ind) = flux
          phys%magnetic_psi(ind) = magnetic_geometry_cache%nodal_psi_normalized(i)

          phys%omega(ind) = omega
          phys%q_cyl(ind) = q_cyl

#ifdef TOR3D
       END DO
#endif
    END DO
    retain_grid = adapt%adaptivity
    IF (PRESENT(startup_check)) retain_grid = retain_grid .OR. startup_check
    IF (input%field_direction_from_element_flux .AND. retain_grid .AND. MPIvar%glob_id==0) THEN
       CALL retain_repair_field(Bphi2D,Bphi_dx2D,Bphi_dy2D,Bphi_dxy2D)
    ELSE
       DEALLOCATE(Bphi_dx2D,Bphi_dy2D,Bphi_dxy2D)
    ENDIF

    phys%Flux2Dmax = MAXVAL(phys%magnetic_flux)

#ifdef PARALL
    CALL MPI_ALLREDUCE(MPI_IN_PLACE, phys%Flux2Dmax, 1, MPI_REAL8, MPI_MAX, MPI_COMM_WORLD, ierr)
#endif

    IF (switch%ME .AND. time%legacy_input) THEN
       index = equilibrium_frame_index(frame)
       time%t_ME = sample%time
       time%dt_ME = 0.d0
       IF (index > 0) time%dt_ME = equilibrium_times(index+1)-equilibrium_times(index)
    ENDIF
    ! Free memory
    IF (ALLOCATED(Br2D)) DEALLOCATE(Br2D, Bz2D)
    IF (ALLOCATED(Bphi2D)) DEALLOCATE(Bphi2D)
    DEALLOCATE(xvec,yvec)
    DEALLOCATE (flux2D)

  END SUBROUTINE load_magnetic_field_grid

#ifdef TOR3D
  SUBROUTINE open_3d_field_input(filename)
    CHARACTER(LEN=*), INTENT(IN) :: filename
    CHARACTER(LEN=1000) :: message, numbered_file
    INTEGER(HID_T) :: file_id
    INTEGER :: last_frame, frame, ierr

    IF (equilibrium_input_open) RETURN
    IF (field_3d_trajectory) THEN
       CALL field_3d_series%open(filename, 'equilibrium', ierr, message, '3D equilibrium')
       CALL abort_on_equilibrium_error(ierr, message)
       file_id = field_3d_series%file()
       CALL field_3d_series%time_points(equilibrium_times)
       CALL field_3d_series%grid(field_3d_r, field_3d_z)
       CALL HDF5_real_vector_reading(file_id, 'grid/phi', field_3d_phi, ierr)
       CALL abort_on_equilibrium_error(ierr, 'Reading the toroidal angles grid/phi')
       CALL check_3d_grid_axes(field_3d_phi, field_3d_r, field_3d_z)
       CALL check_3d_field_shape(file_id, field_3d_series_datasets, &
            [SIZE(field_3d_z),SIZE(field_3d_r),SIZE(field_3d_phi),SIZE(equilibrium_times)])
    ELSE
       last_frame = last_numbered_frame(filename)
       ALLOCATE(equilibrium_times(last_frame+1))
       equilibrium_times = 0.d0
       IF (last_frame > 0) THEN
          CALL numbered_stem(filename, field_3d_stem, ierr, message)
          CALL abort_on_equilibrium_error(ierr, message)
          DO frame = 0, last_frame
             numbered_file = numbered_filename(field_3d_stem, frame)
             CALL HDF5_open(numbered_file, file_id, ierr)
             CALL abort_on_equilibrium_error(ierr, 'Opening 3D field '//TRIM(numbered_file))
             IF (frame == 0) CALL read_3d_frame_grid(file_id, field_3d_phi, field_3d_r, field_3d_z)
             CALL HDF5_real_reading(file_id, equilibrium_times(frame+1), 'time', ierr)
             CALL abort_on_equilibrium_error(ierr, 'Reading time from 3D field frame '//TRIM(numbered_file))
             CALL HDF5_close(file_id)
          ENDDO
          IF (.NOT. ALL(ieee_is_finite(equilibrium_times)) .OR. &
               ANY(equilibrium_times(2:) <= equilibrium_times(:last_frame))) &
               CALL abort_on_equilibrium_error(-1, '3D equilibrium times must be finite and strictly increasing')
       ENDIF
    ENDIF
    CALL configure_magnetic_clock()
    equilibrium_input_open = .TRUE.
  END SUBROUTINE open_3d_field_input

  SUBROUTINE load_3d_field_grid(frame)
    INTEGER, OPTIONAL, INTENT(IN) :: frame
    CHARACTER(LEN=1000) :: filename, stem, message
    INTEGER :: ierr, left, right
    REAL(float) :: actual_time, weight
    REAL(float), ALLOCATABLE :: values(:,:), next_values(:,:)

    filename = equilibrium_input_filename(input%field_path, 0)
    IF (field_3d_trajectory .OR. .NOT. time%legacy_input) CALL open_3d_field_input(filename)
    IF (switch%ME .AND. switch%diff_reverse_Ip) &
         CALL abort_on_equilibrium_error(-1, 'Diffusion scaled by current requires equilibrium current data')

    left = 1
    right = 1
    weight = 0.d0
    IF (.NOT. time%legacy_input) THEN
       CALL locate_series_time(equilibrium_times, time%t_target*simpar%refval_time, &
            left, right, actual_time, weight, ierr, message)
       CALL abort_on_equilibrium_error(ierr, message)
       IF (LEN_TRIM(field_3d_stem) > 0) filename = numbered_filename(field_3d_stem, left-1)
    ELSEIF (field_3d_trajectory .AND. switch%ME) THEN
       left = equilibrium_frame_index(frame)+1
       IF (left < 1 .OR. left > SIZE(equilibrium_times)) &
            CALL abort_on_equilibrium_error(-1, 'Requested 3D field frame is outside input coverage')
       right = left
       time%t_ME = equilibrium_times(left)
       IF (left > 1) time%dt_ME = equilibrium_times(left)-equilibrium_times(left-1)
    ELSEIF (switch%ME) THEN
       CALL numbered_stem(input%field_path, stem, ierr, message)
       CALL abort_on_equilibrium_error(ierr, message)
       filename = numbered_filename(stem, equilibrium_frame_index(frame))
    ENDIF

    ALLOCATE(values(SIZE(phys%magnetic_flux),SIZE(field_3d_datasets)))
    IF (field_3d_trajectory) THEN
       CALL read_3d_field_nodes(filename, values, left)
    ELSE
       CALL read_3d_field_nodes(filename, values)
    ENDIF
    IF (left /= right) THEN
       ALLOCATE(next_values, MOLD=values)
       IF (field_3d_trajectory) THEN
          CALL read_3d_field_nodes(filename, next_values, right)
       ELSE
          CALL read_3d_field_nodes(numbered_filename(field_3d_stem, right-1), next_values)
       ENDIF
       values = (1.d0-weight)*values + weight*next_values
    ENDIF
    phys%B = values(:,:3)
    phys%magnetic_flux = values(:,4)
    phys%omega = simpar%refval_charge/simpar%refval_mass*SQRT(SUM(phys%B**2,DIM=2))*simpar%refval_time
    phys%Flux2Dmin = MINVAL(phys%magnetic_flux)
    phys%Flux2Dmax = MAXVAL(phys%magnetic_flux)
#ifdef PARALL
    CALL MPI_ALLREDUCE(MPI_IN_PLACE, phys%Flux2Dmin, 1, MPI_REAL8, MPI_MIN, MPI_COMM_WORLD, ierr)
    CALL MPI_ALLREDUCE(MPI_IN_PLACE, phys%Flux2Dmax, 1, MPI_REAL8, MPI_MAX, MPI_COMM_WORLD, ierr)
#endif
  END SUBROUTINE load_3d_field_grid

  SUBROUTINE read_3d_field_nodes(filename, values, time_frame)
    CHARACTER(LEN=*), INTENT(IN) :: filename
    REAL(float), INTENT(OUT) :: values(:,:)
    INTEGER, OPTIONAL, INTENT(IN) :: time_frame
    INTEGER(HID_T) :: file_id
    INTEGER :: ierr, plane, first, last
    REAL(float) :: tolerance
    REAL(float), ALLOCATABLE :: phi(:), r(:), z(:), coordinates(:,:)
    CHARACTER(LEN=16) :: datasets(4)

    IF (PRESENT(time_frame)) THEN
       file_id = field_3d_series%file()
       phi = field_3d_phi
       r = field_3d_r
       z = field_3d_z
       datasets = field_3d_series_datasets
    ELSE
       CALL HDF5_open(filename, file_id, ierr)
       CALL abort_on_equilibrium_error(ierr, 'Opening 3D field '//TRIM(filename))
       CALL read_3d_frame_grid(file_id, phi, r, z)
       IF (ALLOCATED(field_3d_phi)) THEN
          IF (SIZE(phi) /= SIZE(field_3d_phi) .OR. SIZE(r) /= SIZE(field_3d_r) .OR. SIZE(z) /= SIZE(field_3d_z)) &
               CALL abort_on_equilibrium_error(-1, '3D field grid shape differs between frames')
          IF (.NOT. time%legacy_input) THEN
             IF (ANY(phi /= field_3d_phi) .OR. ANY(r /= field_3d_r) .OR. ANY(z /= field_3d_z)) &
                  CALL abort_on_equilibrium_error(-1, '3D field coordinates differ between frames')
          ENDIF
       ELSEIF (switch%ME) THEN
          field_3d_phi = phi
          field_3d_r = r
          field_3d_z = z
       ENDIF
       datasets = field_3d_datasets
    ENDIF

    IF (ANY(input%field_dimensions /= 0 .AND. input%field_dimensions /= [SIZE(phi),SIZE(r),SIZE(z)])) &
         CALL abort_on_equilibrium_error(-1, 'field_dimensions must match the 3D field shape (phi,R,Z)')
    tolerance = 1.d-12*MAX(1.d0, MAXVAL(ABS(r)), MAXVAL(ABS(z)))
    IF (Mesh%xmin*phys%lscale < r(1)-tolerance .OR. Mesh%xmax*phys%lscale > r(SIZE(r))+tolerance .OR. &
        Mesh%ymin*phys%lscale < z(1)-tolerance .OR. Mesh%ymax*phys%lscale > z(SIZE(z))+tolerance) &
         CALL abort_on_equilibrium_error(-1, 'Mesh extends outside the 3D field R-Z grid')
    IF (MPIvar%glob_id == 0 .AND. utils%printint > 0) WRITE(6,*) 'Loading 3D magnetic field: ', TRIM(filename)
    coordinates = Mesh%X(:,1:2)*phys%lscale
    DO plane = 1, Mesh%Nnodes_toroidal
       first = (plane-1)*Mesh%Nnodes+1
       last = plane*Mesh%Nnodes
       CALL sample_toroidal_plane(file_id, datasets, phi, r, z, Mesh%toroidal(plane), coordinates, &
            values(first:last,:), time_frame)
    ENDDO
    IF (PRESENT(time_frame)) RETURN
    IF (time%legacy_input .AND. switch%ME) THEN
       CALL HDF5_real_reading(file_id, time%t_ME, 'time', ierr)
       CALL abort_on_equilibrium_error(ierr, 'Reading time from 3D field frame '//TRIM(filename))
       CALL HDF5_real_reading(file_id, time%dt_ME, 'dt', ierr)
       CALL abort_on_equilibrium_error(ierr, 'Reading dt from 3D field frame '//TRIM(filename))
    ENDIF
    CALL HDF5_close(file_id)
  END SUBROUTINE read_3d_field_nodes

  SUBROUTINE read_3d_frame_grid(file_id, phi, r, z)
    INTEGER(HID_T), INTENT(IN) :: file_id
    REAL*8, ALLOCATABLE, INTENT(OUT) :: phi(:), r(:), z(:)
    INTEGER(HSIZE_T), ALLOCATABLE :: dimensions(:)
    INTEGER :: nr, nz, nphi, ierr
    REAL*8 :: tolerance
    REAL*8, ALLOCATABLE :: r_grid(:,:), z_grid(:,:)

    ! HDF5 reports (Z,R,phi) to Fortran for these files.
    CALL HDF5_dataset_shape(file_id, 'flux3D', dimensions, ierr)
    CALL abort_on_equilibrium_error(ierr, 'Reading the shape of flux3D')
    IF (SIZE(dimensions) /= 3) CALL abort_on_equilibrium_error(-1, 'flux3D must have HDF5 shape (phi,R,Z)')
    IF (ANY(dimensions < 2_HSIZE_T) .OR. ANY(dimensions > INT(HUGE(1), HSIZE_T))) &
         CALL abort_on_equilibrium_error(-1, '3D field axes must each have at least two samples')
    nz = INT(dimensions(1))
    nr = INT(dimensions(2))
    nphi = INT(dimensions(3))
    CALL check_3d_field_shape(file_id, field_3d_datasets(:3), [nz,nr,nphi])
    CALL HDF5_real_vector_reading(file_id, 'phi', phi, ierr)
    CALL abort_on_equilibrium_error(ierr, 'Reading the toroidal angles phi')
    IF (SIZE(phi) /= nphi) CALL abort_on_equilibrium_error(-1, 'phi length must match flux3D')

    ALLOCATE(r_grid(nz,nr), z_grid(nz,nr))
    CALL read_3d_grid_coordinates(file_id, 'r2D', r_grid)
    CALL read_3d_grid_coordinates(file_id, 'z2D', z_grid)
    r = r_grid(1,:)
    z = z_grid(:,1)
    tolerance = 1.d-12*MAX(1.d0, MAXVAL(ABS(r)), MAXVAL(ABS(z)))
    IF (MAXVAL(ABS(r_grid-SPREAD(r,1,nz))) > tolerance .OR. &
        MAXVAL(ABS(z_grid-SPREAD(z,2,nr))) > tolerance) &
         CALL abort_on_equilibrium_error(-1, 'r2D and z2D must define a rectilinear grid')
    CALL check_3d_grid_axes(phi, r, z)
  END SUBROUTINE read_3d_frame_grid

  SUBROUTINE check_3d_field_shape(file_id, datasets, shape)
    INTEGER(HID_T), INTENT(IN) :: file_id
    CHARACTER(LEN=*), INTENT(IN) :: datasets(:)
    INTEGER, INTENT(IN) :: shape(:)
    INTEGER(HSIZE_T), ALLOCATABLE :: dimensions(:)
    INTEGER :: component, ierr

    DO component = 1, SIZE(datasets)
       CALL HDF5_dataset_shape(file_id, datasets(component), dimensions, ierr)
       CALL abort_on_equilibrium_error(ierr, 'Reading the shape of '//TRIM(datasets(component)))
       IF (SIZE(dimensions) /= SIZE(shape)) &
            CALL abort_on_equilibrium_error(-1, 'Invalid dataset rank: '//TRIM(datasets(component)))
       IF (ANY(dimensions /= shape)) &
            CALL abort_on_equilibrium_error(-1, 'Dataset shape differs from 3D grid/time: '//TRIM(datasets(component)))
    ENDDO
  END SUBROUTINE check_3d_field_shape

  SUBROUTINE check_3d_grid_axes(phi, r, z)
    REAL(float), INTENT(IN) :: phi(:), r(:), z(:)
    INTEGER :: nphi

    nphi = SIZE(phi)
    IF (nphi < 2 .OR. .NOT. ALL(ieee_is_finite(phi))) &
         CALL abort_on_equilibrium_error(-1, 'Toroidal angles require at least two finite samples')
    IF (ANY(phi(2:) <= phi(:nphi-1)) .OR. phi(nphi)-phi(1) > 2.d0*PI+1.d-12) &
         CALL abort_on_equilibrium_error(-1, 'phi must increase over one toroidal revolution in radians')
    IF (ANY(r(2:) <= r(:SIZE(r)-1)) .OR. ANY(z(2:) <= z(:SIZE(z)-1))) &
         CALL abort_on_equilibrium_error(-1, '3D field R and Z coordinates must increase')
  END SUBROUTINE check_3d_grid_axes

  SUBROUTINE read_3d_grid_coordinates(file_id, name, values)
    INTEGER(HID_T), INTENT(IN) :: file_id
    CHARACTER(LEN=*), INTENT(IN) :: name
    REAL*8, INTENT(OUT) :: values(:,:)
    INTEGER(HSIZE_T), ALLOCATABLE :: dimensions(:)
    INTEGER :: ierr

    CALL HDF5_dataset_shape(file_id, name, dimensions, ierr)
    CALL abort_on_equilibrium_error(ierr, 'Reading the shape of '//name)
    IF (SIZE(dimensions) /= 2) CALL abort_on_equilibrium_error(-1, name//' must have HDF5 shape (R,Z)')
    IF (ANY(dimensions /= SHAPE(values))) &
         CALL abort_on_equilibrium_error(-1, name//' shape must match the flux3D grid')
    CALL HDF5_array2D_reading(file_id, values, name, ierr)
    CALL abort_on_equilibrium_error(ierr, 'Reading '//name)
    IF (.NOT. ALL(ieee_is_finite(values))) CALL abort_on_equilibrium_error(-1, 'Nonfinite coordinates in '//name)
  END SUBROUTINE read_3d_grid_coordinates

  SUBROUTINE toroidal_plane_interval(phi, angle, lower, upper, weight)
    REAL*8, INTENT(IN) :: phi(:), angle
    INTEGER, INTENT(OUT) :: lower, upper
    REAL*8, INTENT(OUT) :: weight
    INTEGER :: nphi
    REAL*8 :: wrapped, upper_angle

    nphi = SIZE(phi)
    wrapped = phi(1) + MODULO(angle-phi(1), 2.d0*PI)
    IF (wrapped > phi(nphi)) THEN
       lower = nphi
       upper = 1
       upper_angle = phi(1) + 2.d0*PI
    ELSE
       lower = binarysearch(nphi, phi, wrapped, 0.d0)
       upper = lower+1
       upper_angle = phi(upper)
    ENDIF
    weight = (wrapped-phi(lower))/(upper_angle-phi(lower))
  END SUBROUTINE toroidal_plane_interval

  SUBROUTINE sample_toroidal_plane(file_id, datasets, phi, r, z, angle, coordinates, values, time_frame)
    INTEGER(HID_T), INTENT(IN) :: file_id
    REAL*8, INTENT(IN) :: phi(:), r(:), z(:), angle, coordinates(:,:)
    REAL*8, INTENT(OUT) :: values(:,:)
    CHARACTER(LEN=*), INTENT(IN) :: datasets(:)
    INTEGER, OPTIONAL, INTENT(IN) :: time_frame
    INTEGER :: nr, nz, ierr, component, node, lower, upper
    REAL*8 :: weight
    REAL*8, ALLOCATABLE :: field(:,:), next_field(:,:), dr(:,:), dz(:,:), drz(:,:)

    CALL toroidal_plane_interval(phi, angle, lower, upper, weight)
    nr = SIZE(r)
    nz = SIZE(z)
    ALLOCATE(field(nz,nr), next_field(nz,nr), dr(nz,nr), dz(nz,nr), drz(nz,nr))
    DO component = 1, SIZE(datasets)
       CALL HDF5_frame_reading(file_id, datasets(component), lower, field, ierr, time_frame)
       CALL abort_on_equilibrium_error(ierr, 'Reading toroidal slice of '//TRIM(datasets(component)))
       IF (weight > 0.d0) THEN
          CALL HDF5_frame_reading(file_id, datasets(component), upper, next_field, ierr, time_frame)
          CALL abort_on_equilibrium_error(ierr, 'Reading toroidal slice of '//TRIM(datasets(component)))
          field = (1.d0-weight)*field + weight*next_field
       ENDIF
       IF (.NOT. ALL(ieee_is_finite(field))) &
            CALL abort_on_equilibrium_error(-1, 'Nonfinite toroidal slice of '//TRIM(datasets(component)))
       CALL build_bicubic_derivatives(nz, z, nr, r, field, dr, dz, drz)
       DO node = 1, SIZE(coordinates,1)
          CALL eval_bicubic_value(nz, z, nr, r, field, dr, dz, drz, &
               coordinates(node,2), coordinates(node,1), values(node,component))
       ENDDO
    ENDDO
  END SUBROUTINE sample_toroidal_plane
#endif

  SUBROUTINE configure_equilibrium_scales(fit_mask, br, bz, sample, frame, alpha_b)
    LOGICAL, ALLOCATABLE, INTENT(IN) :: fit_mask(:,:)
    REAL*8, ALLOCATABLE, INTENT(IN) :: br(:,:), bz(:,:)
    TYPE(equilibrium_sample_t), INTENT(IN) :: sample
    INTEGER, OPTIONAL, INTENT(IN) :: frame
    REAL*8, INTENT(OUT) :: alpha_b
    REAL*8, ALLOCATABLE :: stored_current(:)
    REAL*8 :: stats(4), alpha_j
    INTEGER :: ierr, sample_counts(2)
    LOGICAL :: has_current, metadata_conflict
    TYPE(poloidal_field_fit_t) :: grid_fit

    IF (ALLOCATED(br)) THEN
       CALL fit_poloidal_field_scale(magnetic_equilibrium, br, bz, &
            simpar%refval_length, poloidal_field_fit, fit_mask)
       IF (poloidal_field_fit%full_grid_fallback) THEN
          IF (MPIvar%glob_id == 0) WRITE(6,'(A)') &
               ' WARNING: fewer than four usable in-mesh field samples. Using the full-grid fit.'
       ELSEIF (MPIvar%glob_id == 0) THEN
          CALL fit_poloidal_field_scale(magnetic_equilibrium, br, bz, simpar%refval_length, grid_fit)
          IF (grid_fit%is_valid) WRITE(6,'(A,ES13.5,A,F8.3,A,I0)') &
               ' Full-grid diagnostic only, alpha=', grid_fit%applied_alpha, &
               ', RMS [%]=', 100.d0*grid_fit%applied_relative_rms, ', samples=', grid_fit%sample_count
       ENDIF
    ELSEIF (.NOT. input%compute_from_flux) THEN
       CALL abort_on_equilibrium_error(-1, 'Stored-field mode requires Br and Bz')
    ENDIF
    alpha_b = poloidal_field_fit%applied_alpha
    IF (.NOT. input%compute_from_flux) RETURN

    stats = 0.d0
    sample_counts = 0
    IF (switch%ohmicsrc) THEN
       ! Use a unit coefficient until both reference fits and metadata are available.
       CALL derive_toroidal_current_from_flux(1.d0)
       ALLOCATE(stored_current(SIZE(phys%Jtor)))
       CALL load_stored_toroidal_current(stored_current, frame, has_current)
       IF (has_current) THEN
          CALL toroidal_current_fit_statistics(stored_current, stats, sample_counts)
          CALL fit_toroidal_current_scale(stats(2), stats(1), stats(3), 1.d0, toroidal_current_comparison)
       ENDIF
    ENDIF
    CALL resolve_flux_coefficients(poloidal_field_fit, toroidal_current_comparison, &
         switch%ohmicsrc, sample%cocos, alpha_b, alpha_j, metadata_conflict, ierr)
    CALL abort_on_equilibrium_error(ierr, &
         'Cannot resolve flux coefficients: provide cocos or usable Br/Bz together with Jtor when current is needed')
    IF (MPIvar%glob_id == 0) THEN
       IF (metadata_conflict) WRITE(6,'(A)') &
            ' WARNING: convention metadata conflicts with selected coefficients; references take precedence over cocos.'
       IF (switch%ohmicsrc .AND. ABS(ABS(alpha_b)-ABS(alpha_j)) > 1.d-6*ABS(alpha_b)) &
            WRITE(6,'(A,2ES16.7)') &
            ' WARNING: Br/Bz and Jtor imply different flux normalizations; retaining their independent coefficients: ', alpha_b, alpha_j
    ENDIF
    IF (.NOT. switch%ohmicsrc) RETURN
    CALL fit_toroidal_current_scale(stats(2), stats(1), stats(3), alpha_b, toroidal_current_comparison)
    toroidal_current_comparison%applied_alpha = alpha_j
    toroidal_current_comparison%applied_sign = INT(SIGN(1.d0, alpha_j/alpha_b))
    toroidal_current_comparison%core_sample_count = sample_counts(1)
    toroidal_current_comparison%outside_sample_count = sample_counts(2)
    IF (toroidal_current_comparison%is_valid) &
         toroidal_current_comparison%stored_outside_core_relative_l2 = SQRT(stats(4)/stats(1))
    phys%Jtor = alpha_j*phys%Jtor
    toroidal_current_from_flux = .TRUE.
  END SUBROUTINE configure_equilibrium_scales


   SUBROUTINE collect_physical_wall(wall_coordinates, wall_faces, fit_mask)
     LOGICAL, ALLOCATABLE, INTENT(INOUT) :: fit_mask(:,:)
     REAL*8, ALLOCATABLE, INTENT(OUT) :: wall_coordinates(:, :)
     INTEGER, ALLOCATABLE, INTENT(OUT) :: wall_faces(:, :)
     INTEGER :: i, index, nwall
     INTEGER, ALLOCATABLE :: all_faces(:, :), keep_face(:)
     LOGICAL :: physical_wall_face(Mesh%Nextfaces)
     INTEGER, PARAMETER :: core_cutout_tag = 8 ! Tb_IN
#ifdef PARALL
     INTEGER :: ierr
#endif

     physical_wall_face = .TRUE.
     IF (ALLOCATED(Mesh%periodic_faces)) physical_wall_face = Mesh%periodic_faces == 0
     ! The inner core cutout is a solver boundary outside the physical-wall search.
     physical_wall_face = physical_wall_face .AND. Mesh%boundaryFlag /= core_cutout_tag

#ifdef PARALL
     ALLOCATE(wall_coordinates(Mesh%Nno_glob, 2))
     ALLOCATE(all_faces(Mesh%Nextfaces_glob, Mesh%Nnodesperface))
     ALLOCATE(keep_face(Mesh%Nextfaces_glob))
     wall_coordinates = -HUGE(0.d0)
     all_faces = 0
     keep_face = 0
     DO i = 1, Mesh%Nelems
        IF (Mesh%ghostElems(i) == 0) THEN
           wall_coordinates(Mesh%loc2glob_nodes(Mesh%T(i, :)), :) = &
                Mesh%X(Mesh%T(i, :), 1:2)
        ENDIF
     ENDDO
     DO i = 1, Mesh%Nextfaces
        IF (Mesh%ghostFaces(Mesh%Nintfaces + i) /= 0) CYCLE
        index = Mesh%loc2glob_fa(Mesh%Nintfaces + i) - Mesh%Nintfaces_glob
        all_faces(index, :) = Mesh%loc2glob_nodes(Mesh%Tb(i, :))
        IF (physical_wall_face(i)) keep_face(index) = 1
     ENDDO
     CALL MPI_ALLREDUCE(MPI_IN_PLACE, wall_coordinates, SIZE(wall_coordinates), &
          MPI_REAL8, MPI_MAX, MPI_COMM_WORLD, ierr)
     CALL MPI_ALLREDUCE(MPI_IN_PLACE, all_faces, SIZE(all_faces), MPI_INTEGER, &
          MPI_SUM, MPI_COMM_WORLD, ierr)
     CALL MPI_ALLREDUCE(MPI_IN_PLACE, keep_face, SIZE(keep_face), MPI_INTEGER, &
          MPI_MAX, MPI_COMM_WORLD, ierr)
#else
     ALLOCATE(wall_coordinates(Mesh%Nnodes, 2))
     ALLOCATE(all_faces(Mesh%Nextfaces, Mesh%Nnodesperface))
     ALLOCATE(keep_face(Mesh%Nextfaces))
     wall_coordinates = Mesh%X(:, 1:2)
     all_faces = Mesh%Tb
     keep_face = MERGE(1, 0, physical_wall_face)
#endif
     ! All exterior edges close the computational domain, including the
     ! core cutout. Only the physical wall participates in topology analysis.
     IF (ALLOCATED(fit_mask)) CALL grid_inside_boundary(magnetic_equilibrium%r, magnetic_equilibrium%z, &
          wall_coordinates, all_faces, refElPol%coord1d, fit_mask)
     nwall = COUNT(keep_face == 1)
     ALLOCATE(wall_faces(nwall, Mesh%Nnodesperface))
     index = 0
     DO i = 1, SIZE(all_faces, 1)
        IF (keep_face(i) == 0) CYCLE
        index = index + 1
        wall_faces(index, :) = all_faces(i, :)
     ENDDO
     DEALLOCATE(all_faces, keep_face)
   END SUBROUTINE collect_physical_wall

   SUBROUTINE report_field_fit(alpha, has_reference_field)
     REAL*8, INTENT(IN) :: alpha
     LOGICAL, INTENT(IN) :: has_reference_field
     CHARACTER(LEN=32) :: topology_name, convention_name
     LOGICAL :: fatal_fit

     fatal_fit = poloidal_field_fit%is_valid .AND. input%compute_from_flux .AND. &
          poloidal_field_fit%applied_relative_rms > field_fit_fatal_rms
     IF (MPIvar%glob_id == 0) THEN
        SELECT CASE (magnetic_equilibrium%topology_kind)
        CASE (topology_limited)
           topology_name = 'limited'
        CASE (topology_lower_single_null)
           topology_name = 'lower_single_null'
        CASE DEFAULT
           topology_name = 'unknown'
        END SELECT
        WRITE (6, '(A,A)') ' Magnetic topology: ', TRIM(topology_name)
        WRITE (6, '(A,2ES16.7)') ' Effective/input psiSep: ', &
             magnetic_equilibrium%psi_lcfs, magnetic_equilibrium%psi_sep_input
        WRITE (6, '(A,3ES16.7)') ' Axis R/Z and a_minor [m]: ', &
             magnetic_equilibrium%r_axis*phys%lscale, &
             magnetic_equilibrium%z_axis*phys%lscale, &
             magnetic_equilibrium%a_minor*phys%lscale
        WRITE (6, '(A)') &
             ' Poloidal-field convention: (Br,Bz) = alpha/R*(-dpsi/dZ,dpsi/dR)'
        IF (poloidal_field_fit%is_valid) THEN
           SELECT CASE (poloidal_field_fit%convention_id)
           CASE (field_alpha_plus_one)
              convention_name = '+1'
           CASE (field_alpha_minus_one)
              convention_name = '-1'
           CASE (field_alpha_plus_inverse_two_pi)
              convention_name = '+1/(2*pi)'
           CASE (field_alpha_minus_inverse_two_pi)
              convention_name = '-1/(2*pi)'
           CASE DEFAULT
              convention_name = 'unknown'
           END SELECT
           WRITE (6, '(A,ES16.7,A,A,A,ES16.7)') &
                ' Poloidal-field unconstrained alpha: ', poloidal_field_fit%alpha, &
                '; selected ', TRIM(convention_name), ': ', alpha
           WRITE (6, '(A,F7.3,A,F7.3,A,I0)') &
                ' Poloidal-field RMS unconstrained/applied: ', &
                100.d0*poloidal_field_fit%relative_rms, ' / ', &
                100.d0*poloidal_field_fit%applied_relative_rms, &
                ' %, samples: ', poloidal_field_fit%sample_count
           IF (poloidal_field_fit%canonical_relative_difference > &
                field_alpha_canonical_warning) THEN
              WRITE (6, '(A,F7.2,A)') &
                   ' WARNING: fitted alpha differs from the nearest supported convention by ', &
                   100.d0*poloidal_field_fit%canonical_relative_difference, ' %.'
           ENDIF
           IF (fatal_fit) THEN
              WRITE (6, *) 'ERROR: poloidal-field fit residual exceeds 25% for flux-derived operation.'
           ELSEIF (poloidal_field_fit%applied_relative_rms > field_fit_fatal_rms) THEN
              WRITE (6, *) 'WARNING: stored Bpol is inconsistent with psi by more than 25%.'
           ELSEIF (poloidal_field_fit%applied_relative_rms > field_fit_accepted_rms) THEN
              WRITE (6, *) 'WARNING: poloidal-field fit residual is between 10% and 25%.'
           ENDIF
        ELSEIF (.NOT. input%compute_from_flux) THEN
           WRITE(6,'(A)') ' WARNING: no valid poloidal-field scale fit; using stored Br/Bz.'
        ELSEIF (.NOT. has_reference_field) THEN
           WRITE(6,'(A,ES24.16)') &
                ' WARNING: Br/Bz absent; using resolved poloidal scale, without reference comparison: ', alpha
        ELSE
           WRITE(6,'(A,ES24.16)') &
                ' WARNING: Br/Bz fit failed; using resolved poloidal scale, without reference comparison: ', alpha
        ENDIF
        IF (.NOT. input%compute_from_flux) THEN
           WRITE (6, *) &
                'WARNING: topology/rho come from bicubic psi, while physics uses stored HDF5 Br/Bz and Jtor.'
        ENDIF
     ENDIF
     IF (fatal_fit) STOP
   END SUBROUTINE report_field_fit

  !***********************************************************************
  ! Magnetic field loaded by a hdf5 file in the nodes !TODO modify for 3D
  !***********************************************************************
  SUBROUTINE read_global_nodal_array(file_id, dataset, values)
    INTEGER(HID_T), INTENT(IN) :: file_id
    CHARACTER(LEN=*), INTENT(IN) :: dataset
    REAL*8, INTENT(OUT) :: values(:)
    REAL*8, POINTER :: global_values(:)
    INTEGER(HSIZE_T), ALLOCATABLE :: dimensions(:)
    INTEGER :: n_global, ierr

    n_global = SIZE(values)
#ifdef PARALL
    IF (MPIvar%glob_size > 1) n_global = Mesh%Nno_glob
#endif
    CALL HDF5_dataset_shape(file_id, dataset, dimensions, ierr)
    IF (ierr /= 0) THEN
       IF (MPIvar%glob_id == 0) WRITE(6,*) 'Cannot read nodal equilibrium dataset shape: ', TRIM(dataset)
       STOP 1
    ENDIF
    IF (SIZE(dimensions) /= 1) THEN
       IF (MPIvar%glob_id == 0) WRITE(6,*) 'Nodal equilibrium dataset must be rank one: ', TRIM(dataset)
       STOP 1
    ENDIF
    IF (dimensions(1) /= INT(n_global, HSIZE_T)) THEN
       IF (MPIvar%glob_id == 0) WRITE(6,*) 'Nodal equilibrium length differs from global mesh: ', TRIM(dataset)
       STOP 1
    ENDIF
#ifdef PARALL
    IF (MPIvar%glob_size > 1) THEN
       IF (.NOT. ASSOCIATED(Mesh%loc2glob_nodes)) THEN
          IF (MPIvar%glob_id == 0) WRITE(6,*) 'Nodal equilibrium needs the global node mapping'
          STOP 1
       ENDIF
       IF (SIZE(Mesh%loc2glob_nodes) /= SIZE(values) .OR. &
           ANY(Mesh%loc2glob_nodes < 1) .OR. ANY(Mesh%loc2glob_nodes > n_global)) THEN
          IF (MPIvar%glob_id == 0) WRITE(6,*) 'Nodal equilibrium node mapping does not match the global mesh'
          STOP 1
       ENDIF
    ENDIF
#endif
    ALLOCATE(global_values(n_global))
    CALL HDF5_array1D_reading(file_id, global_values, dataset)
#ifdef PARALL
    IF (MPIvar%glob_size > 1) THEN
       values = global_values(Mesh%loc2glob_nodes)
    ELSE
#endif
       values = global_values
#ifdef PARALL
    ENDIF
#endif
    DEALLOCATE(global_values)
  END SUBROUTINE read_global_nodal_array

  SUBROUTINE load_magnetic_field_nodes(frame)


    USE MPI_OMP, only: MPIvar
    INTEGER, OPTIONAL, INTENT(IN) :: frame
    INTEGER        ::  ierr
    INTEGER        ::  i
    CHARACTER(len=1000) :: fname_complete
    INTEGER(HID_T) :: file_id
    REAL*8, POINTER, DIMENSION(:) :: Br, Bz, Bt, flux
    REAL*8            :: psiSep,dt_ME,t_ME
    INTEGER  :: nnodes
    INTEGER                            :: min_ind(1)
#ifdef PARALL
    REAL*8                              :: minflux_in(2), minflux_out(2)
    INTEGER                           :: my_rank
#endif
#ifdef TOR3D
    nnodes = Mesh%Nnodes*Mesh%Nnodes_toroidal
#else
    nnodes = Mesh%Nnodes
#endif

    ALLOCATE (flux(nnodes))
    ALLOCATE (Br(nnodes))
    ALLOCATE (Bz(nnodes))
    ALLOCATE (Bt(nnodes))

    fname_complete = equilibrium_input_filename(input%field_path, frame)
    IF (MPIvar%glob_id .EQ. 0) THEN
       WRITE (6, *) 'Magnetic field loaded from file: ', TRIM(ADJUSTL(fname_complete))
    ENDIF
    ! Read file
    CALL HDF5_open(fname_complete, file_id, IERR)
    IF (ierr /= 0) STOP 1
    CALL read_global_nodal_array(file_id, 'Br', Br)
    CALL read_global_nodal_array(file_id, 'Bz', Bz)
    CALL read_global_nodal_array(file_id, 'Bt', Bt)
    CALL HDF5_real_reading(file_id, psiSep, 'psiSep')
    CALL read_global_nodal_array(file_id, 'flux', flux)
    IF (switch%ME ) THEN
       CALL HDF5_real_reading(file_id, dt_ME, 'dt')
       CALL HDF5_real_reading(file_id, t_ME, 'time')
    ENDIF
    CALL HDF5_close(file_id)

    phys%B(:, 1) = Br
    phys%B(:, 2) = Bz
    phys%B(:, 3) = Bt
    phys%magnetic_flux = flux

    ! Min and Max flux for inizialization
    phys%Flux2Dmin = MINVAL(phys%magnetic_flux)
    phys%Flux2Dmax = MAXVAL(phys%magnetic_flux)

    !finding magnetic axis
    !finding axis
    min_ind = MINLOC(flux)

    phys%r_axis = Mesh%X(min_ind(1),1)
    phys%z_axis = Mesh%X(min_ind(1),2)

#ifdef PARALL

    CALL MPI_COMM_RANK(MPI_COMM_WORLD, my_rank, ierr)

    minflux_in(1) = phys%Flux2Dmin
    minflux_in(2) = my_rank
    CALL MPI_BARRIER(MPI_COMM_WORLD,ierr)

    CALL MPI_ALLREDUCE(minflux_in,minflux_out,1,MPI_2DOUBLE_PRECISION,MPI_MINLOC, MPI_COMM_WORLD, ierr)
    CALL MPI_BARRIER(MPI_COMM_WORLD,ierr)

    CALL MPI_BCAST(phys%r_axis,1,MPI_REAL8,INT(minflux_out(2)),MPI_COMM_WORLD, ierr)
    CALL MPI_BARRIER(MPI_COMM_WORLD,ierr)

    CALL MPI_BCAST(phys%z_axis,1,MPI_REAL8,INT(minflux_out(2)),MPI_COMM_WORLD, ierr)
    CALL MPI_BARRIER(MPI_COMM_WORLD,ierr)
    CALL MPI_COMM_RANK(MPI_COMM_WORLD, my_rank, ierr)

#endif

#ifdef PARALL
    CALL MPI_BARRIER(MPI_COMM_WORLD,ierr)
    CALL MPI_ALLREDUCE(MPI_IN_PLACE, phys%Flux2Dmax, 1, MPI_REAL8, MPI_MAX, MPI_COMM_WORLD, ierr)
    CALL MPI_BARRIER(MPI_COMM_WORLD,ierr)
    CALL MPI_ALLREDUCE(MPI_IN_PLACE, phys%Flux2Dmin, 1, MPI_REAL8, MPI_MIN, MPI_COMM_WORLD, ierr)
    CALL MPI_BARRIER(MPI_COMM_WORLD,ierr)
#endif

    ! Magnetic flux normalized to separatrix: PSI
    phys%magnetic_psi = (phys%magnetic_flux - phys%Flux2Dmin)/(psiSep - phys%Flux2Dmin)


    DO i = 1, Mesh%Nnodes
       phys%omega(i) = simpar%refval_charge/simpar%refval_mass*SQRT(Br(i)**2+Bz(i)**2+Bt(i)**2)*simpar%refval_time

       phys%q_cyl(i) = ABS(Bt(i))*SQRT((Mesh%X(i,1)-phys%r_axis)**2+(Mesh%X(i,2)-phys%z_axis)**2)/SQRT(Br(i)**2+Bz(i)**2)/Mesh%X(i,1)
       phys%q_cyl(i) = MAX(phys%q_cyl(i),1.)
       phys%q_cyl(i) = MIN(phys%q_cyl(i),1e4)
    ENDDO
    


    IF (switch%ME) THEN
       time%dt_ME = dt_ME
       time%t_ME = t_ME
    ENDIF

    DEALLOCATE (Br, Bz, Bt, flux)
  END SUBROUTINE load_magnetic_field_nodes

#ifdef TOR3D
  !********************************
  ! A subroutine adding RMP or Ripple to an equilibrium not normalized B field
  ! Input:
  !        x, y, t: coordinates x, y and toroidal one
  !        b: (R,Z,Phi) in: computation of B at equilibrium (NOT normalized). out: normalized b with perturbation
  !********************************
  SUBROUTINE addMagneticPerturbation()
    REAL*8                                   :: xc,yc
    REAL*8                                   :: xmax,xmin,ymax,ymin,xm,ym
    REAL*8                                   :: xx,yy,tt,BB
    INTEGER*4                                :: i,j,ind,N2D,N1D
    REAL*8,  DIMENSION(Mesh%Nnodes)          :: x, y
    REAL*8,  DIMENSION(Mesh%Nnodes_toroidal) :: t
    REAL*8, ALLOCATABLE                      :: brmp(:,:), bripple(:,:)
    REAL*8, DIMENSION(2,2)                   :: coilCoord
    INTEGER                                  :: elDiscr, rowNb


    x = Mesh%X(:,1)
    y = Mesh%X(:,2)
    t = Mesh%toroidal
    N2d = SIZE(x,1)
    N1d = SIZE(t,1)
    xmax = Mesh%xmax
    xmin = Mesh%xmin
    ymax = Mesh%ymax
    ymin = Mesh%ymin
    !xmax = 2314.57127827459!Mesh%xmax
    !xmin = 1262.49342451341!Mesh%xmin
    !ymax = 526.038926880589!Mesh%ymax
    !ymin = -526.038926880589!Mesh%ymin
    xm = 0.5*(xmax+xmin)
    ym = 0.5*(ymax+ymin)

    xc = -0.5
    yc = -0.5

    ! RMP part testcase 61-69
    ALLOCATE(brmp(N2d*N1d,3))
    ALLOCATE(bripple(N2d*N1d,3))
    brmp = 0.
    bripple = 0.
    IF (switch%RMP) THEN ! RMP
       elDiscr = 16
       ALLOCATE(magn%coils_rmp(magn%nbCoils_rmp*4*elDiscr,6,magn%nbRow)) !4 because square, 6: 2 positions (start/stop) and 3 coordinates
       IF (magn%nbRow.EQ.2) THEN
          ! Upper row
          rowNb = 1
          coilCoord(1,1) = 0.95*xmax ! R coordinate top, upper row
          coilCoord(2,1) = ym + 3./4.*(ymax - ym) ! Z coordinate top, upper row
          coilCoord(1,2) = 1.05*xmax ! R coordinate bottom, upper row
          coilCoord(2,2) = ym + 1./4.*(ymax - ym) ! Z coordinate bottom, upper row
          CALL calcRMPField(brmp, coilCoord, rowNb, elDiscr)
          ! Lower row
          rowNb = 2
          coilCoord(1,1) = 1.05*xmax ! R coordinate top, lower row
          coilCoord(2,1) = ym - 1./4.*(ymax - ym) ! Z coordinate top, lower row
          coilCoord(1,2) = 0.95*xmax ! R coordinate bottom, lower row
          coilCoord(2,2) = ym - 3./4.*(ymax - ym) ! Z coordinate bottom, lower row
          CALL calcRMPField(brmp, coilCoord, rowNb, elDiscr)
       ELSE
          WRITE(6, *) 'TODO: not implemented yet'
          STOP
       ENDIF
    ENDIF

    IF (switch%Ripple) THEN ! Ripple
       elDiscr = 32
       ALLOCATE(magn%coils_ripple(magn%nbCoils_ripple*elDiscr,6))
       CALL calcRippleField(bripple, elDiscr)
    ENDIF

    DO i=1,N2d
       DO j=1,N1d
          xx = x(i)
          yy = y(i)
          tt = t(j)
          ind = (j-1)*N2d+i

          phys%B(ind,1) = phys%B(ind,1) + brmp(ind,1) + bripple(ind,1)
          phys%B(ind,2) = phys%B(ind,2) + brmp(ind,2) + bripple(ind,2)
          phys%B(ind,3) = phys%B(ind,3) + brmp(ind,3) + bripple(ind,3)

          BB = SQRT(phys%B(ind,1)**2 + phys%B(ind,2)**2 + phys%B(ind,3)**2)
          !phys%B(ind,1) = phys%B(ind,1)/BB
          !phys%B(ind,2) = phys%B(ind,2)/BB
          !phys%B(ind,3) = phys%B(ind,3)/BB
          phys%bperturb(ind,1) = (brmp(ind,1) + bripple(ind,1))!/BB
          phys%bperturb(ind,2) = (brmp(ind,2) + bripple(ind,2))!/BB
          phys%bperturb(ind,3) = (brmp(ind,3) + bripple(ind,3))!/BB
       END DO
    END DO
    DEALLOCATE(brmp,bripple)
  END SUBROUTINE addMagneticPerturbation


  !********************************
  ! A subroutine drawing the (rectangular) coils for RMP and computing B RMP field
  ! Input:
  !        brmp: (R,Z,Phi) computation of B (not normalized) generated by coils.
  !        coilCoord: (2,2) with in each colum the (R,Z) coordinates of top (bottom) of the coils in a row
  !           ex: (1,1): R top, (2,1): Z top, (1,2): R bottom, (2,2): Z bottom
  !        rowNb: current number of row
  !********************************
  SUBROUTINE calcRMPField(brmp, coilCoord, rowNb, elDiscr)
    REAL*8,  DIMENSION(:,:), INTENT(inout)       :: brmp
    REAL*8,  DIMENSION(2,2), INTENT(in)          :: coilCoord
    INTEGER, INTENT(in)                          :: rowNb,elDiscr

    REAL*8,  DIMENSION(Mesh%Nnodes)              :: x, y
    REAL*8,  DIMENSION(Mesh%Nnodes_toroidal)     :: t
    REAL*8                                       :: tmax, aLcoil, phiCoil
    REAL*8                                       :: spaceBetwCoil, dlxx, dlyy, dlzz
    REAL*8                                       :: x0, y0, z0, xxc, yyc, zzc, cos_phi, sin_phi
    REAL*8                                       :: rrx, rry, rrz, rr2, rr3
    REAL*8                                       :: Bx, By, Bz, dBx, dBy, dBz
    INTEGER                                      :: i, j, k, l, N2d, N1d, i2d, i1d, ind, par
    REAL*8, DIMENSION(magn%nbCoils_RMP, 4)       :: xx, yy, zz

    x = Mesh%X(:,1)
    y = Mesh%X(:,2)
    t = Mesh%toroidal
    ! Size of the domain
    tmax = 2*pi !numer%tmax
    N2d = SIZE(x,1)
    N1d = SIZE(t,1)

    aLcoil = (coilCoord(1,1) + coilCoord(1,2))/2.0*magn%torElongCoils_rmp
    spaceBetwCoil = (tmax - magn%nbCoils_rmp*magn%torElongCoils_rmp)/magn%nbCoils_rmp
    IF (spaceBetwCoil.LE.-0.01) THEN
       WRITE(6,*) "Error in RMP coils: widths of coils in a row to much for the chosen toroidal expansion"
       WRITE(6,*) "Negative space between coils: ", spaceBetwCoil
       STOP
    ENDIF
    ! Be careful to the direction of the coil (4 corners from bottom right then trigo)
    ! Creation of the n_coils_row by rotation (in row/ toroidal direction)
    DO i=1,magn%nbCoils_RMP
       phiCoil = tmax*(i-1)/magn%nbCoils_rmp + spaceBetwCoil

       xx(i,1) = coilCoord(1,2)*COS(phiCoil) - (-aLcoil/2.0)*SIN(phiCoil)
       yy(i,1) = coilCoord(1,2)*SIN(phiCoil) + (-alcoil/2.0)*COS(phiCoil)
       zz(i,1) = coilCoord(2,2)

       xx(i,2) = coilCoord(1,2)*COS(phiCoil) - (aLcoil/2.0)*SIN(phiCoil)
       yy(i,2) = coilCoord(1,2)*SIN(phiCoil) + (alcoil/2.0)*COS(phiCoil)
       zz(i,2) = coilCoord(2,2)

       xx(i,3) = coilCoord(1,1)*COS(phiCoil) - (aLcoil/2.0)*SIN(phiCoil)
       yy(i,3) = coilCoord(1,1)*SIN(phiCoil) + (alcoil/2.0)*COS(phiCoil)
       zz(i,3) = coilCoord(2,1)

       xx(i,4) = coilCoord(1,1)*COS(phiCoil) - (-aLcoil/2.0)*SIN(phiCoil)
       yy(i,4) = coilCoord(1,1)*SIN(phiCoil) + (-alcoil/2.0)*COS(phiCoil)
       zz(i,4) = coilCoord(2,1)
    ENDDO

    !Saving the coils coordinates for drawing
    !Loop on coils
    ind = 0
    DO i=1,magn%nbCoils_rmp
       !Loop on the 4 parts of a coil: 1->2, 2->3, 3->4, 4->1
       DO j=1,4
          IF (j.LE.3) THEN
             k = j + 1
          ELSE
             k = 1
          ENDIF
          dlxx = (xx(i,k)-xx(i,j))/elDiscr
          dlyy = (yy(i,k)-yy(i,j))/elDiscr
          dlzz = (zz(i,k)-zz(i,j))/elDiscr
          ! Loop on elements of coils for writing coils coordinates
          DO l=1,elDiscr
             ind = ind + 1
             magn%coils_rmp(ind,1,rowNb) = (l-1)*dlxx + xx(i,j)
             magn%coils_rmp(ind,3,rowNb) = (l-1)*dlyy + yy(i,j)
             magn%coils_rmp(ind,5,rowNb) = (l-1)*dlzz + zz(i,j)

             magn%coils_rmp(ind,2,rowNb) = l*dlxx + xx(i,j)
             magn%coils_rmp(ind,4,rowNb) = l*dlyy + yy(i,j)
             magn%coils_rmp(ind,6,rowNb) = l*dlzz + zz(i,j)
          ENDDO
       ENDDO
    ENDDO

    ! RMP hard coded with Biot and Savard law (see phd E. Nardon and ERGOS)
    DO i2d=1,N2d
       DO i1d=1,N1d
          ! In cartesian coordinates (for Biot and Savard)
          Bx = 0.0
          By = 0.0
          Bz = 0.0

          cos_phi = COS(t(i1d))
          sin_phi = SIN(t(i1d))
          x0 = x(i2d)*cos_phi
          y0 = x(i2d)*sin_phi
          z0 = y(i2d)
          ind = (i1d-1)*N2d+i2d

          !Loop on coils
          DO i=1,magn%nbCoils_rmp
             IF ((magn%parite.EQ.1).OR.(magn%parite.EQ.-1)) THEN
                par = magn%parite*(-1)**i
             ELSE
                par = (-1)**i
             ENDIF
             !Loop on the 4 parts of a coil: 1->2, 2->3, 3->4, 4->1
             DO j=1,4
                IF (j.LE.3) THEN
                   k = j + 1
                ELSE
                   k = 1
                ENDIF

                dlxx = (xx(i,k)-xx(i,j))/elDiscr
                dlyy = (yy(i,k)-yy(i,j))/elDiscr
                dlzz = (zz(i,k)-zz(i,j))/elDiscr
                ! Loop on elements of coils for writing coils coordinates
                ! rr is the r vector in Biot and Savard
                DO l=1,elDiscr
                   xxc = (l-1)*dlxx + xx(i,j)
                   yyc = (l-1)*dlyy + yy(i,j)
                   zzc = (l-1)*dlzz + zz(i,j)

                   rrx = x0 - xxc
                   rry = y0 - yyc
                   rrz = z0 - zzc

                   rr2 = rrx**2 + rry**2 + rrz**2
                   rr3 = rr2**(3./2)

                   dBx = par*(dlyy*rrz-dlzz*rry)/rr3/phys%lscale
                   dBy = par*(dlzz*rrx-dlxx*rrz)/rr3/phys%lscale
                   dBz = par*(dlxx*rry-dlyy*rrx)/rr3/phys%lscale

                   Bx = Bx + dBx
                   By = By + dBy
                   Bz = Bz + dBz
                ENDDO ! end elements of one coil
             ENDDO ! end 4 parts of one coil
          ENDDO ! end loop on coils
          ! Br, Bz, Bt
          brmp(ind,1) = brmp(ind,1) + magn%amp_rmp*(Bx*cos_phi + By*sin_phi)
          brmp(ind,2) = brmp(ind,2) + magn%amp_rmp*Bz
          brmp(ind,3) = brmp(ind,3) + magn%amp_rmp*(-Bx*sin_phi + By*cos_phi)
       ENDDO
    ENDDO
  END SUBROUTINE calcRMPField

  !********************************
  ! A subroutine drawing the toroidal coils for ripple and computing B ripple field
  ! Input:
  !        bripple: (R,Z,Phi) computation of B (not normalized) generated by coils minus averaged value of B.
  !        amp: amplitude of the magnetic field defined as the ratio of the coil current and the plasma current (in TK3X)
  !        triang: triangularity
  !        ellip: ellipticity
  !********************************
  SUBROUTINE calcRippleField(bripple, elDiscr)
    REAL*8,  DIMENSION(:,:), INTENT(inout)       :: bripple
    INTEGER, INTENT(in)                          :: elDiscr

    REAL*8,  DIMENSION(Mesh%Nnodes)              :: x, y
    REAL*8,  DIMENSION(Mesh%Nnodes_toroidal)     :: t
    REAL*8,  DIMENSION(Mesh%Nnodes,3)            :: bripple_av
    REAL*8                                       :: minRadius, tmax, thetaCoil, phiCoil, csteR
    REAL*8                                       :: dlxx, dlyy, dlzz
    REAL*8                                       :: x0, y0, z0, cos_phi, sin_phi
    REAL*8                                       :: rrx, rry, rrz, rr2, rr3
    REAL*8                                       :: Bx, By, Bz, dBx, dBy, dBz
    INTEGER                                      :: i, j, k, N2d, N1d, i2d, i1d, ind, par
    REAL*8, DIMENSION(:,:), ALLOCATABLE          :: xx, yy, zz

    x = Mesh%X(:,1)
    y = Mesh%X(:,2)
    t = Mesh%toroidal
    ! Size of the domain
    tmax = 2*pi !numer%tmax
    N2d = SIZE(x,1)
    N1d = SIZE(t,1)
    csteR = 1.4
    minRadius = MAX(Mesh%xmax - Mesh%xmin, Mesh%ymax - Mesh%ymin)/2.0

    ALLOCATE(xx(magn%nbCoils_ripple, elDiscr))
    ALLOCATE(yy(magn%nbCoils_ripple, elDiscr))
    ALLOCATE(zz(magn%nbCoils_ripple, elDiscr))

    ! Creation of the N_coils by rotation (in row/ toroidal direction)
    ! Need to create coils a0round full torus to avoid B-field inconsistency
    DO i=1,magn%nbCoils_ripple
       ! Shift from 0 for first phi to avoid non-axisymmetry
       phiCoil = tmax*(i-1)/magn%nbCoils_ripple + tmax/(2*magn%nbCoils_ripple)
       ! The coil is centered at (R0, 0) in each poloidal plane.
       DO j = 1,elDiscr
          thetaCoil = 2*PI*j/elDiscr
          xx(i, j) = (geom%R0/phys%lscale + csteR*minRadius*COS(thetaCoil + magn%triang*SIN(thetaCoil)))*COS(phiCoil)
          yy(i, j) = (geom%R0/phys%lscale + csteR*minRadius*COS(thetaCoil + magn%triang*SIN(thetaCoil)))*SIN(phiCoil)
          zz(i, j) = magn%ellip*csteR*minRadius*SIN(thetaCoil)
       ENDDO
    ENDDO

    !Saving the coils coordinates for drawing
    !Loop on coils
    ind = 0
    DO i=1,magn%nbCoils_ripple
       DO j=1,elDiscr
          IF (j.LT.elDiscr) THEN
             k = j + 1
          ELSE
             k = 1
          ENDIF
          ind = ind + 1
          magn%coils_ripple(ind,1) = xx(i,j)
          magn%coils_ripple(ind,3) = yy(i,j)
          magn%coils_ripple(ind,5) = zz(i,j)

          magn%coils_ripple(ind,2) = xx(i,k)
          magn%coils_ripple(ind,4) = yy(i,k)
          magn%coils_ripple(ind,6) = zz(i,k)
       ENDDO
    ENDDO

    ! Ripple hard coded with Biot and Savard law (see phd E. Nardon and ERGOS)
    DO i2d=1,N2d
       DO i1d=1,N1d
          ! In cartesian coordinates (for Biot and Savard)
          Bx = 0.0
          By = 0.0
          Bz = 0.0

          cos_phi = COS(t(i1d))
          sin_phi = SIN(t(i1d))
          x0 = x(i2d)*cos_phi
          y0 = x(i2d)*sin_phi
          z0 = y(i2d)
          ind = (i1d-1)*N2d+i2d

          !Loop on coils
          DO i=1,magn%nbCoils_ripple
             par = 1 !(-1)**i
             ! Loop on elements of coils for writing coils coordinates
             ! rr is the r vector in Biot and Savard
             DO j=1,elDiscr
                IF (j.LT.elDiscr) THEN
                   k = j + 1
                ELSE
                   k = 1
                ENDIF

                rrx = x0 - xx(i,j)
                rry = y0 - yy(i,j)
                rrz = z0 - zz(i,j)

                dlxx = xx(i,k)-xx(i,j)
                dlyy = yy(i,k)-yy(i,j)
                dlzz = zz(i,k)-zz(i,j)

                rr2 = rrx**2 + rry**2 + rrz**2
                rr3 = rr2**(3./2)

                dBx = par*(dlyy*rrz-dlzz*rry)/rr3/phys%lscale
                dBy = par*(dlzz*rrx-dlxx*rrz)/rr3/phys%lscale
                dBz = par*(dlxx*rry-dlyy*rrx)/rr3/phys%lscale

                Bx = Bx + dBx
                By = By + dBy
                Bz = Bz + dBz
             ENDDO ! end elements of one coil
          ENDDO ! end loop on coils
          ! Br, Bz, Bt
          bripple(ind,1) = bripple(ind,1) + magn%amp_ripple*(Bx*cos_phi + By*sin_phi)
          bripple(ind,2) = bripple(ind,2) + magn%amp_ripple*Bz
          bripple(ind,3) = bripple(ind,3) + magn%amp_ripple*(-Bx*sin_phi + By*cos_phi)
       ENDDO
    ENDDO
    ! Compute the ripple average
    bripple_av = 0.
    DO i2d=1,N2d
       DO i1d=1,N1d
          ind = (i1d-1)*N2d+i2d
          bripple_av(i2d,1) = bripple_av(i2d,1) + bripple(ind,1)
          bripple_av(i2d,2) = bripple_av(i2d,2) + bripple(ind,2)
          bripple_av(i2d,3) = bripple_av(i2d,3) + bripple(ind,3)
       ENDDO
    ENDDO
    bripple_av = bripple_av/SIZE(t,1)
    ! Substract the mean along phi to the magnetic field to only keep the ripple
    ! minloc can be necessary to find the correct index in the global matrix bripple_av to substract to the local matrix bripple
    ! When bripple and phys%bripple are the same size, loc must be equal to ind (which unfortunately is NOT the case for a few
    ! index).
    DO i2d=1,N2d
       !loc = minloc(abs(mesh%X(:,1) - x(i2d)) + abs(mesh%X(:,2) - y(i2d)),1)
       ! Fortran 2008 only !!!
       !if (any(mesh%T(1:size(T,1)/2,:).eq.loc)) then
       !   loc = minloc(abs(mesh%X(:,1) - x(i2d)) + abs(mesh%X(:,2) - y(i2d)),1, BACK=.FALSE.)
       !else
       !   loc = minloc(abs(mesh%X(:,1) - x(i2d)) + abs(mesh%X(:,2) - y(i2d)),1, BACK=.TRUE.)
       !endif
       DO i1d=1,N1d
          ind = (i1d-1)*N2d+i2d
          !bripple(ind,1) = bripple(ind,1) - phys%bripple(loc, 1)
          !bripple(ind,2) = bripple(ind,2) - phys%bripple(loc, 2)
          !bripple(ind,3) = bripple(ind,3) - phys%bripple(loc, 3)
          bripple(ind,1) = bripple(ind,1) - bripple_av(i2d, 1)
          bripple(ind,2) = bripple(ind,2) - bripple_av(i2d, 2)
          bripple(ind,3) = bripple(ind,3) - bripple_av(i2d, 3)
       ENDDO
    ENDDO
    DEALLOCATE(xx,yy,zz)
  END SUBROUTINE calcRippleField
#endif

  SUBROUTINE set_toroidal_current(frame)
    INTEGER, OPTIONAL, INTENT(IN) :: frame

    IF (utils%printint > 0 .AND. MPIvar%glob_id == 0) THEN
       WRITE (6, *) '*************************************************'
       WRITE (6, *) '*          SETTING TOROIDAL CURRENT             *'
       WRITE (6, *) '*************************************************'
    ENDIF

    IF (toroidal_current_from_flux) THEN
       CALL report_toroidal_current_fit()
    ELSE
       IF (input%compute_from_flux .AND. MPIvar%glob_id == 0) THEN
          WRITE (6, *) &
               'WARNING: no bicubic psi geometry; falling back to stored HDF5 Jtor.'
       ENDIF
       CALL load_stored_toroidal_current(phys%Jtor,frame)
    ENDIF

    CALL computeIplasma()
    IF (MPIvar%glob_id == 0) WRITE (6, *) 'I_p =  ', phys%I_p, '[MA]'
  END SUBROUTINE set_toroidal_current

  SUBROUTINE derive_toroidal_current_from_flux(alpha)
    REAL*8, INTENT(IN) :: alpha
    INTEGER :: i, ind
#ifdef TOR3D
    INTEGER :: j
#endif
    REAL*8 :: x, y, jtor_value
    LOGICAL :: is_valid

    phys%Jtor = 0.d0
    DO i = 1, Mesh%Nnodes
       IF (magnetic_geometry_cache%nodal_region(i) /= magnetic_region_core) CYCLE
       x = Mesh%X(i, 1)
       y = Mesh%X(i, 2)
       CALL evaluate_flux_derived_toroidal_current(magnetic_equilibrium, x, y, &
            simpar%refval_length, alpha, jtor_value, is_valid)
       IF (.NOT. is_valid) THEN
          IF (MPIvar%glob_id == 0) WRITE (6, *) &
               'ERROR: invalid flux-derived Jtor at solver node ', i, x, y
          STOP
       ENDIF
       ind = i
#ifdef TOR3D
       DO j = 1, Mesh%Nnodes_toroidal
          ind = (j - 1)*Mesh%Nnodes + i
#endif
          phys%Jtor(ind) = jtor_value
#ifdef TOR3D
       ENDDO
#endif
    ENDDO

  END SUBROUTINE derive_toroidal_current_from_flux

  SUBROUTINE load_stored_toroidal_current(jtor_at_nodes, frame, available)
    REAL*8, INTENT(OUT) :: jtor_at_nodes(:)
    INTEGER, OPTIONAL, INTENT(IN) :: frame
    LOGICAL, OPTIONAL, INTENT(OUT) :: available
    INTEGER        :: i,ip,jp,ind
#ifdef TOR3D
    INTEGER        :: j
#endif
    REAL*8, ALLOCATABLE :: Jtor(:,:)
    REAL*8, ALLOCATABLE, DIMENSION(:) :: xvec, yvec
    REAL*8, ALLOCATABLE, DIMENSION(:,:) :: Jtor_dx2D, Jtor_dy2D, Jtor_dxy2D
    REAL*8                            :: x,y
    ! Allocate storing space in phys
    jtor_at_nodes = 0.d0

    CALL read_current_input(frame, Jtor, xvec, yvec)
    IF (PRESENT(available)) available = ALLOCATED(Jtor)
    IF (.NOT. ALLOCATED(Jtor)) THEN
       IF (PRESENT(available)) RETURN
       CALL abort_on_equilibrium_error(-1, 'Stored-current mode requires Jtor')
    ENDIF
    xvec = xvec/phys%lscale
    yvec = yvec/phys%lscale
    ip = SIZE(yvec)
    jp = SIZE(xvec)
    input%jtor_dimensions = [ip, jp]
    ALLOCATE(Jtor_dx2D(ip,jp))
    ALLOCATE(Jtor_dy2D(ip,jp))
    ALLOCATE(Jtor_dxy2D(ip,jp))
    CALL build_bicubic_derivatives(ip, yvec, jp, xvec, Jtor, Jtor_dx2D, &
         Jtor_dy2D, Jtor_dxy2D)

    DO i = 1, Mesh%Nnodes
       x = Mesh%X(i,1)
       y = Mesh%X(i,2)
       ind = i
#ifdef TOR3D
       DO j = 1, Mesh%Nnodes_toroidal
          ind = (j - 1)*Mesh%Nnodes + i
#endif
          CALL eval_bicubic_value(ip, yvec, jp, xvec, Jtor, Jtor_dx2D, &
               Jtor_dy2D, Jtor_dxy2D, y, x, jtor_at_nodes(ind))
#ifdef TOR3D
       ENDDO
#endif
    ENDDO

    DEALLOCATE(Jtor, xvec, yvec, Jtor_dx2D, Jtor_dy2D, Jtor_dxy2D)

  END SUBROUTINE load_stored_toroidal_current

  SUBROUTINE read_current_input(frame, jtor, r, z)
    INTEGER, OPTIONAL, INTENT(IN) :: frame
    REAL*8, ALLOCATABLE, INTENT(OUT) :: jtor(:,:), r(:), z(:)
    TYPE(equilibrium_sample_t) :: sample

    IF (uses_equilibrium_grid()) THEN
       CALL sample_magnetic_input(frame, sample)
       IF (.NOT. ALLOCATED(sample%jtor)) RETURN
       CALL equilibrium_input%current_grid(r, z)
       CALL MOVE_ALLOC(sample%jtor, jtor)
    ELSE
       CALL read_legacy_current_input(frame, jtor, r, z)
    ENDIF
  END SUBROUTINE read_current_input

  SUBROUTINE read_legacy_current_input(frame, jtor, r, z)
    INTEGER, OPTIONAL, INTENT(IN) :: frame
    REAL*8, ALLOCATABLE, INTENT(OUT) :: jtor(:,:), r(:), z(:)
    REAL*8, ALLOCATABLE :: r2d(:,:), z2d(:,:)
    INTEGER(HID_T) :: file_id
    INTEGER :: ierr, ip, jp
    REAL*8 :: dt_me, t_me
    CHARACTER(LEN=1000) :: filename

    filename = equilibrium_input_filename(input%jtor_path, frame)
    CALL HDF5_open(filename, file_id, ierr)
    CALL abort_on_equilibrium_error(ierr, 'Cannot open legacy current input: '//TRIM(filename))
    CALL equilibrium_grid_dimensions(file_id, [CHARACTER(LEN=8) :: 'r2D', 'z2D', 'Jtor'], ip, jp)
    ALLOCATE(r2d(ip,jp), z2d(ip,jp), jtor(ip,jp))
    CALL HDF5_array2D_reading(file_id, r2d, 'r2D')
    CALL HDF5_array2D_reading(file_id, z2d, 'z2D')
    CALL HDF5_array2D_reading(file_id, jtor, 'Jtor')
    IF (switch%ME) THEN
       CALL HDF5_real_reading(file_id, dt_me, 'dt')
       CALL HDF5_real_reading(file_id, t_me, 'time')
    ENDIF
    CALL HDF5_close(file_id)
    r = r2d(1,:)
    z = z2d(:,1)
    IF (switch%ME) THEN
       IF (ABS(dt_me-time%dt_ME) > 1.d-12 .OR. ABS(t_me-time%t_ME) > 1.d-12) &
            CALL abort_on_equilibrium_error(-1, 'Time in current and in nodal equilibrium files differs')
    ENDIF
  END SUBROUTINE read_legacy_current_input

  SUBROUTINE toroidal_current_fit_statistics(stored_toroidal_current, stats, sample_counts)
    REAL*8, INTENT(OUT) :: stats(4)
    INTEGER, INTENT(OUT) :: sample_counts(2)
    REAL*8, INTENT(IN) :: stored_toroidal_current(:)
    REAL*8 :: element_coordinates(refElPol%Nnodes2D, 2)
    REAL*8 :: derived_nodes(refElPol%Nnodes2D), stored_nodes(refElPol%Nnodes2D)
    REAL*8 :: derived_gauss(refElPol%NGauss2D), stored_gauss(refElPol%NGauss2D)
    REAL*8 :: jacobian_11(refElPol%NGauss2D), jacobian_12(refElPol%NGauss2D)
    REAL*8 :: jacobian_21(refElPol%NGauss2D), jacobian_22(refElPol%NGauss2D)
    REAL*8 :: det_jacobian(refElPol%NGauss2D), weight
    INTEGER :: iel, igauss
#ifdef PARALL
    INTEGER :: ierr
#endif

    IF (.NOT. magnetic_geometry_cache%is_initialized) RETURN
    stats = 0.d0
    sample_counts = 0
    DO iel = 1, Mesh%Nelems
#ifdef PARALL
       IF (Mesh%ghostElems(iel) /= 0) CYCLE
#endif
       element_coordinates = Mesh%X(Mesh%T(iel, :), 1:2)
       derived_nodes = phys%Jtor(Mesh%T(iel, :))
       stored_nodes = stored_toroidal_current(Mesh%T(iel, :))
       derived_gauss = MATMUL(refElPol%N2D, derived_nodes)
       stored_gauss = MATMUL(refElPol%N2D, stored_nodes)
       jacobian_11 = MATMUL(refElPol%Nxi2D, element_coordinates(:, 1))
       jacobian_12 = MATMUL(refElPol%Nxi2D, element_coordinates(:, 2))
       jacobian_21 = MATMUL(refElPol%Neta2D, element_coordinates(:, 1))
       jacobian_22 = MATMUL(refElPol%Neta2D, element_coordinates(:, 2))
       det_jacobian = jacobian_11*jacobian_22 - jacobian_21*jacobian_12

       DO igauss = 1, refElPol%NGauss2D
          weight = refElPol%gauss_weights2D(igauss)*ABS(det_jacobian(igauss))
          IF (magnetic_geometry_cache%volume_region(igauss, iel) == &
               magnetic_region_core) THEN
             stats(1) = stats(1) + weight*stored_gauss(igauss)**2
             stats(2) = stats(2) + weight*derived_gauss(igauss)**2
             stats(3) = stats(3) + weight*derived_gauss(igauss)* &
                  stored_gauss(igauss)
             sample_counts(1) = sample_counts(1) + 1
          ELSE
             stats(4) = stats(4) + weight*stored_gauss(igauss)**2
             sample_counts(2) = sample_counts(2) + 1
          ENDIF
       ENDDO
    ENDDO

#ifdef PARALL
    CALL MPI_ALLREDUCE(MPI_IN_PLACE, stats, SIZE(stats), MPI_REAL8, MPI_SUM, &
         MPI_COMM_WORLD, ierr)
    CALL MPI_ALLREDUCE(MPI_IN_PLACE, sample_counts, SIZE(sample_counts), &
         MPI_INTEGER, MPI_SUM, MPI_COMM_WORLD, ierr)
#endif
  END SUBROUTINE toroidal_current_fit_statistics

  SUBROUTINE report_toroidal_current_fit()
    IF (.NOT. toroidal_current_comparison%is_valid) THEN
       IF (MPIvar%glob_id == 0) WRITE(6,'(A,ES16.7)') &
            ' WARNING: no valid Jtor reference fit; using resolved current coefficient: ', &
            toroidal_current_comparison%applied_alpha
       RETURN
    ENDIF
    IF (MPIvar%glob_id == 0) THEN
       WRITE (6, '(A,2ES16.7,A,F8.3,A)') &
            ' Jtor unconstrained/applied coefficient: ', &
            toroidal_current_comparison%alpha, toroidal_current_comparison%applied_alpha, &
            '; core RMS vs stored: ', &
            100.d0*toroidal_current_comparison%core_relative_l2, &
            ' %'
       IF (toroidal_current_comparison%core_relative_l2 > &
            jtor_comparison_warning) WRITE (6, '(A)') &
            ' WARNING: flux-derived and stored core Jtor differ by more than 25% in relative L2.'
       IF (toroidal_current_comparison%stored_outside_core_relative_l2 > &
            stored_jtor_outside_core_warning) WRITE (6, '(A)') &
            ' WARNING: stored Jtor outside the detected core exceeds 1% of its core L2 norm.'
    ENDIF
  END SUBROUTINE report_toroidal_current_fit

  SUBROUTINE loadMagneticFieldFromExperimentalData()



    USE MPI_OMP, only: MPIvar
    INTEGER        :: ierr,k,ip,jp,i,ind
    REAL*8,POINTER,DIMENSION(:,:) :: r2D,z2D,flux2D,Br2D,Bz2D,Bphi2D
    REAL*8,ALLOCATABLE,DIMENSION(:)   :: xvec,yvec,Bmod
    REAL*8                            :: x,y, Br, Bz, Bt, flux
#ifdef TOR3D
    INTEGER        :: j

#endif
    CHARACTER(LEN=25) :: fname = 'WEST_54487'
    CHARACTER(10)  :: npr,nid,nit
    CHARACTER(len=1000) :: fname_complete
    INTEGER(HID_T) :: file_id

    ! Dimensions of the file storing the magnetic field for West
    ip = 457
    jp = 457
    ALLOCATE(r2D(ip,jp))
    ALLOCATE(z2D(ip,jp))
    ALLOCATE(flux2D(ip,jp))
    ALLOCATE(Br2D(ip,jp))
    ALLOCATE(Bz2D(ip,jp))
    ALLOCATE(Bphi2D(ip,jp))
    ALLOCATE(Bmod(Mesh%Nnodes))

    ! File name
    WRITE(nit, "(i10)") time%it+1
    nit = TRIM(ADJUSTL(nit))
    k = INDEX(nit, " ") -1

    IF (MPIvar%glob_size.GT.1) THEN
       WRITE(nid,*) MPIvar%glob_id+1
       WRITE(npr,*) MPIvar%glob_size
       fname_complete = TRIM(ADJUSTL(fname))//'_'//TRIM(ADJUSTL(nid))//'_'//TRIM(ADJUSTL(npr))//'_'//REPEAT("0", 4 - k)//TRIM(ADJUSTL(nit))//'.h5'
    ELSE
       fname_complete = TRIM(ADJUSTL(fname))//'_'//REPEAT("0", 4 - k)//TRIM(ADJUSTL(nit))//'.h5'
    END IF

    WRITE(6,*) 'Magnetic field loaded from file: ', TRIM(ADJUSTL(fname_complete))

    ! Read file
    CALL HDF5_open(fname_complete,file_id,IERR)
    CALL HDF5_array2D_reading(file_id,r2D,'r2D')
    CALL HDF5_array2D_reading(file_id,z2D,'z2D')
    CALL HDF5_array2D_reading(file_id,flux2D,'flux2D')
    CALL HDF5_array2D_reading(file_id,Br2D,'Br2D')
    CALL HDF5_array2D_reading(file_id,Bz2D,'Bz2D')
    CALL HDF5_array2D_reading(file_id,Bphi2D,'Bphi2D')
    CALL HDF5_close(file_id)

    ! Apply length scale
    r2D = r2D/phys%lscale
    z2D = z2D/phys%lscale



    ! Interpolate
    ALLOCATE (xvec(jp))
    ALLOCATE (yvec(ip))
    xvec = r2D(1, :)
    yvec = z2D(:, 1)
    DO i = 1, Mesh%Nnodes
       x = Mesh%X(i,1)
       y = Mesh%X(i,2)
       Br = interpolate(ip, yvec, jp, xvec, Br2D, y, x, 1e-12)
       Bz = interpolate(ip, yvec, jp, xvec, Bz2D, y, x, 1e-12)
       Bt = interpolate(ip, yvec, jp, xvec, Bphi2D, y, x, 1e-12)
       flux = interpolate(ip, yvec, jp, xvec, flux2D, y, x, 1e-12)
       ind = i
#ifdef TOR3D
       DO j = 1, Mesh%Nnodes_toroidal
          ind = (j - 1)*Mesh%Nnodes + i
#endif
          phys%B(ind, 1) = Br
          phys%B(ind, 2) = Bz
          phys%B(ind, 3) = Bt
          phys%magnetic_flux(ind) = flux
#ifdef TOR3D
       END DO
#endif
    END DO

    ! Free memory
    DEALLOCATE(Br2D,Bz2D,Bphi2D,xvec,yvec)
    DEALLOCATE(r2D,z2D,flux2D)

  END SUBROUTINE loadMagneticFieldFromExperimentalData

  SUBROUTINE computeIplasma()
    REAL*8  	:: Xel(refElPol%Nnodes2D,2),xyg(refElPol%NGauss2D,2),dvolu
    REAL*8		:: Jtorel(refElPol%Nnodes2D),Jtorg(refElPol%NGauss2D)
    REAL*8		:: J11(refElPol%NGauss2D),J12(refElPol%NGauss2D)
    REAL*8		:: J21(refElPol%NGauss2D),J22(refElPol%NGauss2D)
    REAL*8		:: detJ(refElPol%NGauss2D)
    INTEGER	  :: iel,g
#ifdef PARALL
    INTEGER   :: ierr
#endif

    phys%I_p = 0.

    DO iel = 1, Mesh%Nelems
       ! Coordinates of the nodes of the element
       Xel = Mesh%X(Mesh%T(iel,:),:)

       ! Toroidal current of the nodes of the element
       Jtorel = phys%Jtor(Mesh%T(iel,:))

       ! Gauss points position
       xyg = MATMUL(refElPol%N2D,Xel)

       ! Toroidal current at Gauss points
       Jtorg = MATMUL(refElPol%N2D,Jtorel)
       IF (toroidal_current_from_flux .AND. &
            magnetic_geometry_cache%is_initialized) THEN
          WHERE (magnetic_geometry_cache%volume_region(:, iel) /= &
               magnetic_region_core) Jtorg = 0.d0
       ENDIF

       ! Jacobian
       J11 = MATMUL(refElPol%Nxi2D,Xel(:,1))                             ! ng x 1
       J12 = MATMUL(refElPol%Nxi2D,Xel(:,2))                             ! ng x 1
       J21 = MATMUL(refElPol%Neta2D,Xel(:,1))                          ! ng x 1
       J22 = MATMUL(refElPol%Neta2D,Xel(:,2))                          ! ng x 1
       detJ = J11*J22 - J21*J12                 			           ! determinant of the Jacobian

#ifdef PARALL
       IF (Mesh%ghostElems(iel) .EQ. 0) THEN
#endif

          ! Loop in 2D Gauss points
          DO g = 1, refElPol%NGauss2D
             ! Integration weight
             dvolu = refElPol%gauss_weights2D(g)*detJ(g)

             ! Compute I plasma
             phys%I_p = phys%I_p + Jtorg(g)*dvolu*phys%lscale**2

          END DO

#ifdef PARALL
       ENDIF
#endif

    END DO

#ifdef PARALL
    CALL MPI_ALLREDUCE(MPI_IN_PLACE, phys%I_p, 1, MPI_REAL8, MPI_SUM, MPI_COMM_WORLD, ierr)
#endif

    ! Toroidal current in [MA]
    phys%I_p = phys%I_p/1.e6

  END SUBROUTINE computeIplasma

  SUBROUTINE initialize_puff()

    IF (utils%printint > 0) THEN
       IF(MPIvar%glob_id .EQ. 0) THEN
          WRITE (6, *) '*************************************************'
          WRITE (6, *) '*             INITIALIZING PUFF                 *'
          WRITE (6, *) '*************************************************'
       ENDIF
    END IF

#ifdef NEUTRAL
    IF (time%legacy_input .AND. .NOT. switch%ME) THEN
       IF (MPIvar%glob_id .EQ. 0) THEN
          WRITE(6,*) 'Puff is analytical'
       ENDIF
    ELSE
       ! The initial frame has dt=0. Feedback is first updated for an endpoint,
       ! before its solve; restart controller history must remain untouched here.
       IF (time%it == 0) THEN
          phys%feedback_integral_error = 0.d0
          phys%feedback_previous_error = 0.d0
          phys%feedback_integral_error_xpr = 0.d0
          phys%feedback_previous_error_xpr = 0.d0
          phys%feedback_derivative_history = Feedback_derivative_history_type()
          phys%feedback_derivative_history_xpr = Feedback_derivative_history_type()
          phys%n_li = 0.d0
       ENDIF
    END IF
#endif
    ! Cache the configured chords for the initial solution file without
    ! sampling the controller or changing its restored history.
    IF (.NOT. time%legacy_input .OR. (switch%ME .AND. switch%testcase >= 50 .AND. switch%testcase <= 59)) THEN
       IF (switch%target_variable >= 1 .AND. switch%target_variable <= 3) &
            CALL read_control_curve(density_curve, input%target_density_path, 'target_density')
       IF (switch%target_variable == 3 .AND. switch%impurity_radiation) &
            CALL read_control_curve(xpr_curve, input%target_density_xpr_path, 'target_density')
    ENDIF
    IF (.NOT. time%legacy_input) CALL SetParticleSource(update_feedback=.FALSE.)
  ENDSUBROUTINE initialize_puff

  INTEGER FUNCTION equilibrium_frame_index(frame) RESULT(index)
    INTEGER, OPTIONAL, INTENT(IN) :: frame
    ! Default: rebuild the equilibrium of the current state, including remeshing.
    ! A new advance explicitly requests the next endpoint before incrementing it.
    index = time%it
    IF (PRESENT(frame)) index = frame
  END FUNCTION equilibrium_frame_index

SUBROUTINE read_1D_diffusion_profiles()
   CHARACTER(LEN=1000) :: fname
   INTEGER(HID_T)    :: file_id
   INTEGER           :: IERR

   fname = input%diffusion_1D_path
   CALL HDF5_open(fname, file_id, IERR)
   CALL HDF5_integer_reading(file_id, phys%rho_1D_size, 'size')
   ALLOCATE(phys%rho_1D(phys%rho_1D_size))
   ALLOCATE(phys%diff_n_1D(phys%rho_1D_size))
   ALLOCATE(phys%diff_u_1D(phys%rho_1D_size))
   ALLOCATE(phys%diff_e_1D(phys%rho_1D_size))
   ALLOCATE(phys%diff_ee_1D(phys%rho_1D_size))
   CALL HDF5_array1D_reading(file_id, phys%rho_1D, 'rho_pol')
   CALL HDF5_array1D_reading(file_id, phys%diff_n_1D, 'd')
   CALL HDF5_array1D_reading(file_id, phys%diff_u_1D, 'mu')
   CALL HDF5_array1D_reading(file_id, phys%diff_e_1D, 'chii')
   CALL HDF5_array1D_reading(file_id, phys%diff_ee_1D, 'chie')
   CALL HDF5_close(file_id)
   phys%rho_1D_max = MAXVAL(phys%rho_1D)
   phys%rho_1D_min = MINVAL(phys%rho_1D)
   !adimensionalization
   phys%diff_n_1D = phys%diff_n_1D*simpar%refval_time/simpar%refval_length**2
   phys%diff_u_1D = phys%diff_u_1D*simpar%refval_time/simpar%refval_length**2
   phys%diff_e_1D = phys%diff_e_1D*simpar%refval_time/simpar%refval_length**2
   phys%diff_ee_1D = phys%diff_ee_1D*simpar%refval_time/simpar%refval_length**2
   IF (MPIvar%glob_id .EQ. 0) THEN
      WRITE(6,*) '1D diffusion profiles loaded from file: ', TRIM(ADJUSTL(fname))
   END IF
END SUBROUTINE read_1D_diffusion_profiles

SUBROUTINE open_control_series(path, dataset, file_id, n)
   CHARACTER(LEN=*), INTENT(IN) :: path, dataset
   INTEGER(HID_T), INTENT(OUT) :: file_id
   INTEGER, INTENT(OUT) :: n
   CHARACTER(LEN=1000) :: filename
   INTEGER(HSIZE_T), ALLOCATABLE :: dimensions(:), time_dimensions(:)
   INTEGER :: ierr

   CALL resolve_input_filename(path, '.h5', filename, ierr)
   IF (ierr /= 0) THEN
      IF (MPIvar%glob_id == 0) WRITE(6,*) 'Control input file not found: ', TRIM(filename)
      STOP 1
   ENDIF
   CALL HDF5_open(filename, file_id, ierr)
   IF (ierr /= 0) THEN
      IF (MPIvar%glob_id == 0) WRITE(6,*) 'Cannot open control input: ', TRIM(filename)
      STOP 1
   ENDIF
   CALL HDF5_dataset_shape(file_id, dataset, dimensions, ierr)
   IF (ierr == 0) CALL HDF5_dataset_shape(file_id, 'time', time_dimensions, ierr)
   IF (ierr /= 0) THEN
      IF (MPIvar%glob_id == 0) WRITE(6,*) 'Cannot read control dataset shape: ', TRIM(filename), ' ', TRIM(dataset)
      CALL HDF5_close(file_id)
      STOP 1
   ENDIF
   IF (SIZE(dimensions) /= 1 .OR. SIZE(time_dimensions) /= 1) THEN
      IF (MPIvar%glob_id == 0) WRITE(6,*) 'Control values and time must be rank one: ', TRIM(filename)
      CALL HDF5_close(file_id)
      STOP 1
   ENDIF
   IF (dimensions(1) /= time_dimensions(1)) THEN
      IF (MPIvar%glob_id == 0) WRITE(6,*) 'Control dataset length differs from time: ', TRIM(filename), ' ', TRIM(dataset)
      CALL HDF5_close(file_id)
      STOP 1
   ENDIF
   IF (dimensions(1) < 2 .OR. dimensions(1) > INT(HUGE(n), HSIZE_T)) THEN
      IF (MPIvar%glob_id == 0) WRITE(6,*) 'Invalid control series length: ', dimensions(1), ' ', TRIM(filename)
      CALL HDF5_close(file_id)
      STOP 1
   ENDIF
   n = INT(dimensions(1))
END SUBROUTINE open_control_series

SUBROUTINE read_control_curve(curve, path, dataset)
   TYPE(control_curve_t), INTENT(INOUT) :: curve
   CHARACTER(LEN=*), INTENT(IN) :: path, dataset
   INTEGER(HID_T) :: file_id
   INTEGER :: n, ierr, coordinate
#ifdef TOR3D
   LOGICAL :: has_phi
#endif
   REAL*8 :: feedback_chord(4)
   CHARACTER(LEN=7), PARAMETER :: chord_names(4) = &
        [CHARACTER(LEN=7) :: 'x_lower', 'x_upper', 'y_lower', 'y_upper']

   IF (curve%path == path .AND. ALLOCATED(curve%times)) RETURN
   curve = control_curve_t()
   CALL open_control_series(path, dataset, file_id, n)
   ALLOCATE(curve%times(n), curve%values(n))
   CALL HDF5_array1D_reading(file_id, curve%values, dataset, ierr)
   CALL check_control_read(file_id, path, dataset, ierr)
   CALL HDF5_array1D_reading(file_id, curve%times, 'time', ierr)
   CALL check_control_read(file_id, path, 'time', ierr)
   IF (dataset == 'target_density') THEN
      DO coordinate = 1, SIZE(chord_names)
         CALL HDF5_real_reading(file_id, curve%chord(coordinate), TRIM(chord_names(coordinate)), ierr)
         CALL check_control_read(file_id, path, TRIM(chord_names(coordinate)), ierr)
      ENDDO
#ifdef TOR3D
      CALL H5Lexists_f(file_id, 'phi', has_phi, ierr)
      CALL check_control_read(file_id, path, 'phi', ierr)
      IF (has_phi) THEN
         CALL HDF5_real_reading(file_id, curve%phi, 'phi', ierr)
         CALL check_control_read(file_id, path, 'phi', ierr)
         IF (.NOT. ieee_is_finite(curve%phi)) ERROR STOP 'Density feedback requires a finite phi in radians'
      ELSE
         curve%phi = 0.d0
         IF (MPIvar%glob_id == 0) WRITE(6,'(3A)') &
              'Warning: missing /phi in ', TRIM(path), '. Using phi = 0 rad for 3D density feedback.'
      ENDIF
      IF (ALL(curve%chord([1,3]) == curve%chord([2,4]))) ERROR STOP 'Density feedback requires distinct endpoints'
#endif
   ENDIF
   CALL HDF5_close(file_id)
   IF (ANY(.NOT. ieee_is_finite(curve%times)) .OR. ANY(.NOT. ieee_is_finite(curve%values)) .OR. &
       ANY(.NOT. ieee_is_finite(curve%chord)) .OR. ANY(curve%times(2:) <= curve%times(:n-1))) THEN
      IF (MPIvar%glob_id == 0) WRITE(6,*) 'Invalid control values or timestamps: ', TRIM(path), ' ', TRIM(dataset)
      STOP 1
   ENDIF
   curve%path = path
   IF (dataset == 'target_density' .AND. utils%line_integrated_density_diagnostics .AND. &
       switch%target_variable /= 0) THEN
      feedback_chord = curve%chord([1,3,2,4]) ! R1,Z1,R2,Z2, as in the diagnostic input
      ! Reversed endpoints describe the same chord. Each measurement keeps its own.
      IF (MIN(MAXVAL(ABS(feedback_chord-input%density_chord)), &
              MAXVAL(ABS(feedback_chord-input%density_chord([3,4,1,2])))) > &
              1.d-10*MAX(1.d0,MAXVAL(ABS(feedback_chord)))) THEN
         IF (MPIvar%glob_id == 0) WRITE(6,'(3A)') &
              'Warning: diagnostic density_chord differs from feedback chord in ',TRIM(path), &
              '; each uses its own chord'
      ENDIF
   ENDIF
   IF (MPIvar%glob_id == 0) WRITE(6,*) 'Control curve loaded: ', TRIM(path), ' ', TRIM(dataset)
END SUBROUTINE read_control_curve

SUBROUTINE check_control_read(file_id, path, dataset, ierr)
   INTEGER(HID_T), INTENT(IN) :: file_id
   CHARACTER(LEN=*), INTENT(IN) :: path, dataset
   INTEGER, INTENT(IN) :: ierr

   IF (ierr == 0) RETURN
   CALL HDF5_close(file_id)
   IF (MPIvar%glob_id == 0) WRITE(6,*) &
        'Control input error: cannot read required dataset ', TRIM(dataset), ' in ', TRIM(path)
   STOP 1
END SUBROUTINE check_control_read

SUBROUTINE sample_control_curve(curve, path, dataset, value, n, physical_time)
   TYPE(control_curve_t), INTENT(INOUT) :: curve
   CHARACTER(LEN=*), INTENT(IN) :: path, dataset
   REAL(float), INTENT(OUT) :: value
   INTEGER, INTENT(OUT) :: n
   REAL(float), OPTIONAL, INTENT(IN) :: physical_time
   INTEGER :: left, right, ierr
   REAL(float) :: target_time, actual_time, weight
   CHARACTER(LEN=256) :: message

   CALL read_control_curve(curve, path, dataset)
   n = SIZE(curve%times)
   target_time = time%t_ME
   IF (.NOT. time%legacy_input) target_time = time%t_target*simpar%refval_time
   IF (PRESENT(physical_time)) target_time = physical_time
   CALL locate_series_time(curve%times, target_time, left, right, actual_time, weight, ierr, message)
   IF (ierr /= 0) THEN
      IF (MPIvar%glob_id == 0) WRITE(6,*) 'Control input error: ', TRIM(path), ' ', TRIM(message)
      STOP 1
   ENDIF
   IF (left == right) THEN
      value = curve%values(left)
   ELSE
      value = curve%values(left)*(curve%times(right)-actual_time)/(curve%times(right)-curve%times(left)) + &
              curve%values(right)*(actual_time-curve%times(left))/(curve%times(right)-curve%times(left))
   ENDIF
END SUBROUTINE sample_control_curve

SUBROUTINE save_feedback_chords(physics_group)
   INTEGER(HID_T), INTENT(IN) :: physics_group

   CALL write_chord('feedback_chord', density_curve)
   IF (switch%target_variable == 3 .AND. switch%impurity_radiation) &
        CALL write_chord('feedback_chord_xpr', xpr_curve)
CONTAINS
   SUBROUTINE write_chord(name, curve)
      CHARACTER(LEN=*), INTENT(IN) :: name
      TYPE(control_curve_t), INTENT(IN) :: curve
      INTEGER(HID_T) :: group_id

      IF (.NOT. ALLOCATED(curve%times)) RETURN
      CALL HDF5_group_create(name, physics_group, group_id)
      ! Match diagnostics/density_chord endpoint order: R1, Z1, R2, Z2.
      CALL HDF5_array1D_saving(group_id, curve%chord([1,3,2,4]), 4, 'endpoints_m')
#ifdef TOR3D
      CALL HDF5_real_saving(group_id, curve%phi, 'phi_rad')
#endif
      CALL HDF5_group_close(group_id)
   END SUBROUTINE write_chord
END SUBROUTINE save_feedback_chords

SUBROUTINE clear_control_curves()
   puff_curve = control_curve_t()
   density_curve = control_curve_t()
   xpr_curve = control_curve_t()
   impurity_curve = control_curve_t()
   zeff_curve = control_curve_t()
END SUBROUTINE clear_control_curves

LOGICAL FUNCTION control_file_requested(path)
   CHARACTER(LEN=*), INTENT(IN) :: path
   control_file_requested = (time%legacy_input .AND. .NOT. uses_3d_field_grid()) .OR. LEN_TRIM(path) > 0
END FUNCTION control_file_requested

SUBROUTINE SetParticleSource(update_feedback)
   LOGICAL, OPTIONAL, INTENT(IN) :: update_feedback
   LOGICAL :: advance_feedback

   advance_feedback = .TRUE.
   IF (PRESENT(update_feedback)) advance_feedback = update_feedback
   IF (.NOT. time%legacy_input .OR. (switch%testcase >= 50 .AND. switch%testcase <= 59)) THEN
      SELECT CASE (switch%target_variable)
      CASE (0, 2)
         IF (control_file_requested(input%puff_path)) &
              CALL load_puff_from_file(input%puff_path, input%puff_dimension)
         IF (switch%target_variable == 2 .AND. advance_feedback) &
              CALL adjust_recycling_to_target_density(input%target_density_path, input%target_density_dimension)
      CASE (1, 3)
         IF (advance_feedback) &
              CALL adjust_puff_to_target_density(input%target_density_path, input%target_density_dimension)
      END SELECT
      IF (switch%impurity_radiation) THEN
         IF (switch%target_variable == 3) THEN
            IF (advance_feedback) &
                 CALL adjust_impurity_concentration_to_target_density_xpr(input%target_density_xpr_path, &
                      input%target_density_xpr_dimension)
         ELSEIF (control_file_requested(input%impurity_concentration_path)) THEN
            CALL load_impurity_concentration(input%impurity_concentration_path, input%impurity_concentration_dimension)
         ENDIF
      ENDIF
      IF (control_file_requested(input%zeff_path)) CALL load_zeff(input%zeff_path, input%zeff_dimension)
   ENDIF

END SUBROUTINE SetParticleSource

SUBROUTINE load_puff_from_file(fname, puff_len)
   CHARACTER(LEN=1000), INTENT(IN) :: fname
   INTEGER, INTENT(OUT) :: puff_len

   CALL sample_control_curve(puff_curve, fname, 'puff', phys%puff, puff_len)
   IF (MPIvar%glob_id == 0) WRITE(6,*) 'puff = ', phys%puff
END SUBROUTINE load_puff_from_file

SUBROUTINE sample_target_density(curve, path, n, target, measured)
#ifdef TOR3D
   USE density_diagnostics_module, ONLY: measure_feedback_chord_3d
#endif
   TYPE(control_curve_t), INTENT(INOUT) :: curve
   CHARACTER(LEN=*), INTENT(IN) :: path
   INTEGER, INTENT(OUT) :: n
   REAL(float), INTENT(OUT) :: target, measured

   CALL sample_control_curve(curve, path, 'target_density', target, n)
   target = target/2.d0
#ifdef TOR3D
   CALL measure_feedback_chord_3d(curve%chord([1,3,2,4]), curve%phi, measured)
#else
   CALL compute_line_integrated_density(curve%chord(1), curve%chord(2), curve%chord(3), curve%chord(4), measured)
#endif
   phys%n_li = measured
END SUBROUTINE sample_target_density

SUBROUTINE adjust_puff_to_target_density(fname_density, density_len)
   CHARACTER(LEN=1000), INTENT(IN) :: fname_density
   INTEGER, INTENT(OUT) :: density_len
   REAL(float) :: target, measured

   CALL sample_target_density(density_curve, fname_density, density_len, target, measured)
   CALL adjust_puff_feedback(target, measured)
   IF (MPIvar%glob_id == 0) WRITE(6,*) 'puff = ', phys%puff
END SUBROUTINE adjust_puff_to_target_density

SUBROUTINE adjust_impurity_concentration_to_target_density_xpr(fname_xpr_density, density_xpr_len)
   CHARACTER(LEN=1000), INTENT(IN) :: fname_xpr_density
   INTEGER, INTENT(OUT) :: density_xpr_len
   REAL(float) :: target, measured

   CALL sample_target_density(xpr_curve, fname_xpr_density, density_xpr_len, target, measured)
   CALL adjust_impurity_concentration_feedback(target, measured)
   IF (MPIvar%glob_id == 0) WRITE(6,*) 'impurity_concentration = ', phys%impurity_concentrations(1)
END SUBROUTINE adjust_impurity_concentration_to_target_density_xpr

SUBROUTINE adjust_recycling_to_target_density(fname_density, density_len)
   CHARACTER(LEN=1000), INTENT(IN) :: fname_density
   INTEGER, INTENT(OUT) :: density_len
   REAL(float) :: target, measured

   CALL sample_target_density(density_curve, fname_density, density_len, target, measured)
   CALL adjust_recycling_feedback(target, measured)
   IF (MPIvar%glob_id == 0) WRITE(6,*) 'recycling = ', phys%Re
END SUBROUTINE adjust_recycling_to_target_density

SUBROUTINE load_impurity_concentration(fname_impurity, impurity_concentration_len)
   CHARACTER(LEN=1000), INTENT(IN) :: fname_impurity
   INTEGER, INTENT(OUT) :: impurity_concentration_len

   CALL sample_control_curve(impurity_curve, fname_impurity, 'impurity_concentration', &
        phys%impurity_concentrations(1), impurity_concentration_len)
   IF (MPIvar%glob_id == 0) WRITE(6,*) 'impurity_concentration = ', phys%impurity_concentrations(1)
END SUBROUTINE load_impurity_concentration

SUBROUTINE load_zeff(fname_zeff, zeff_len)
   CHARACTER(LEN=1000), INTENT(IN) :: fname_zeff
   INTEGER, INTENT(OUT) :: zeff_len

   CALL sample_control_curve(zeff_curve, fname_zeff, 'zeff', phys%Zeff, zeff_len)
   IF (MPIvar%glob_id == 0) WRITE(6,*) 'Zeff = ', phys%Zeff
END SUBROUTINE load_zeff

REAL(float) FUNCTION feedback_timestep() RESULT(dt)
   dt = time%dt_ME
   IF (.NOT. time%legacy_input) dt = time%dt*simpar%refval_time
END FUNCTION feedback_timestep

REAL(float) FUNCTION feedback_derivative(target, measured, history) RESULT(slope)
   REAL(float), INTENT(IN) :: target, measured
   TYPE(Feedback_derivative_history_type), INTENT(INOUT) :: history
   REAL(float) :: sample_time, elapsed, dt

   dt = feedback_timestep()
   sample_time = time%t*simpar%refval_time
   slope = 0.d0
   IF (time%it == 0) history = Feedback_derivative_history_type()
   IF (history%initialized) THEN
      elapsed = sample_time-history%measurement_time
      IF (dt <= 0.d0 .OR. elapsed <= 0.d0) THEN
         IF (MPIvar%glob_id == 0) WRITE(6,*) 'Feedback requires positive proposed and elapsed measurement intervals'
         STOP 1
      ENDIF
      slope = (target-history%target)/dt - (measured-history%measurement)/elapsed
   ENDIF
   history = Feedback_derivative_history_type(target, measured, sample_time, .TRUE.)
END FUNCTION feedback_derivative

SUBROUTINE reconstruct_feedback_derivative_history(history, previous_error, previous_dt, xpr)
   TYPE(Feedback_derivative_history_type), INTENT(OUT) :: history
   REAL(float), INTENT(IN) :: previous_error, previous_dt
   LOGICAL, INTENT(IN) :: xpr
   REAL(float) :: target, seconds
   INTEGER :: n

   seconds = time%t*simpar%refval_time
   IF (xpr) THEN
      CALL sample_control_curve(xpr_curve, input%target_density_xpr_path, 'target_density', target, n, seconds)
   ELSE
      CALL sample_control_curve(density_curve, input%target_density_path, 'target_density', target, n, seconds)
   ENDIF
   target = target/2.d0
   history = Feedback_derivative_history_type(target, target-previous_error, seconds-previous_dt, .TRUE.)
END SUBROUTINE reconstruct_feedback_derivative_history

#ifndef TOR3D
SUBROUTINE compute_line_integrated_density(x_lower, x_upper, y_lower, y_upper, nli)
   REAL*8, INTENT(IN) :: x_lower, x_upper, y_lower, y_upper
   REAL*8, INTENT(OUT) :: nli
   INTEGER :: qp, Nn2D
#ifdef PARALL
   INTEGER :: ierr
#endif
   REAL*8 :: linex(1000), liney(1000), n_i(Mesh%Nelems*refElPol%Nnodes2D)
   REAL*8 :: X(Mesh%Nnodes,2), u(Mesh%Nelems*refElPol%Nnodes2D,phys%Neq)
   INTEGER :: T(Mesh%Nelems,refElPol%Nnodes2D)
   INTEGER :: i

   qp = SIZE(linex)
   Nn2D = refElPol%Nnodes2D
   X = mesh%X
   T = mesh%T
   nli = 0.
   linex = (/(x_lower + (x_upper - x_lower)/1000.*(i-1), i=1, 1000)/)/phys%lscale
   liney = (/(y_lower + (y_upper - y_lower)/1000.*(i-1), i=1, 1000)/)/phys%lscale
   u = TRANSPOSE(RESHAPE(sol%u,[phys%Neq,SIZE(sol%u)/phys%Neq]))
   n_i = u(:,1)

#ifndef PARALL
   CALL lineintegration(qp, linex, liney, n_i, X, T, Nn2D, nli)
#else
   CALL lineintegration(qp, linex, liney, n_i, X, T, Nn2D,Mesh%ghostElems, nli)
   CALL MPI_ALLREDUCE(MPI_IN_PLACE, nli, 1, MPI_REAL8, MPI_SUM, MPI_COMM_WORLD, ierr)
#endif
   nli = nli*simpar%refval_density
END SUBROUTINE compute_line_integrated_density
#endif

SUBROUTINE adjust_puff_feedback(target_density, nli)
   REAL*8, INTENT(IN) :: target_density, nli
   REAL*8 :: control_signal, anti_windup_gain, dt, derivative

   dt = feedback_timestep()
   derivative = feedback_derivative(target_density, nli, phys%feedback_derivative_history)

   IF (MPIvar%glob_id .EQ. 0) THEN
       WRITE(6,*) 'n_li = ', nli, ' [m^-2]'
       WRITE(6,*) 'n_litarget = ', target_density, '[m^-2]'
   END IF   

   ! Initialize integral error and previous error on the first timestep
   IF (time%it .EQ. 0) THEN
       phys%feedback_integral_error = 0.0
       phys%feedback_previous_error = target_density - nli
   END IF

   ! Calculate the control signal
   control_signal = phys%puff + phys%feedback_propotional_gain * (target_density - nli) + &
                            phys%feedback_integral_gain * phys%feedback_integral_error + &
                            phys%feedback_derivative_gain * derivative
   IF (MPIvar%glob_id .EQ. 0) THEN
      WRITE(6,*) 'Proportional impact: ', phys%feedback_propotional_gain * (target_density - nli)
      WRITE(6,*) 'Integral impact: ', phys%feedback_integral_gain * phys%feedback_integral_error
      WRITE(6,*) 'Derivative impact: ', phys%feedback_derivative_gain * derivative
   END IF
   ! Saturate the control signal
   phys%puff = MAX(control_signal, 0.0)

   ! Back-calculate the integral error to prevent windup
   anti_windup_gain = 0.01  ! Tunable parameter
   phys%feedback_integral_error = phys%feedback_integral_error + &
                                                 anti_windup_gain * (phys%puff - control_signal)

   ! Update the integral error only if the output is not saturated
   IF (phys%puff > 0.0) THEN
       phys%feedback_integral_error = phys%feedback_integral_error + (target_density - nli) * dt
   END IF

   ! Update the previous error
   phys%feedback_previous_error = target_density - nli
END SUBROUTINE adjust_puff_feedback

SUBROUTINE adjust_impurity_concentration_feedback(target_density, nli)
   REAL*8, INTENT(IN) :: target_density, nli
   REAL*8 :: control_signal, anti_windup_gain, dt, derivative

   dt = feedback_timestep()
   derivative = feedback_derivative(target_density, nli, phys%feedback_derivative_history_xpr)

   IF (MPIvar%glob_id .EQ. 0) THEN
       WRITE(6,*) 'X-point n_li = ', nli, ' [m^-2]'
       WRITE(6,*) 'X-point n_litarget = ', target_density, '[m^-2]'
   END IF   

   ! Initialize integral error and previous error on the first timestep
   IF (time%it .EQ. 0) THEN
       phys%feedback_integral_error_xpr = 0.0
       phys%feedback_previous_error_xpr = target_density - nli
   END IF

   ! Calculate the control signal
   control_signal = phys%impurity_concentrations(1) + phys%feedback_propotional_gain_xpr * (target_density - nli) + &
                            phys%feedback_integral_gain_xpr * phys%feedback_integral_error_xpr + &
                            phys%feedback_derivative_gain_xpr * derivative
   IF (MPIvar%glob_id .EQ. 0) THEN
      WRITE(6,*) 'XPR Proportional impact: ', phys%feedback_propotional_gain_xpr * (target_density - nli)
      WRITE(6,*) 'XPR Integral impact: ', phys%feedback_integral_gain_xpr * phys%feedback_integral_error_xpr
      WRITE(6,*) 'XPR Derivative impact: ', phys%feedback_derivative_gain_xpr * derivative
   END IF

   ! Saturate the control signal
   phys%impurity_concentrations(1) = MAX(control_signal, 0.0)

   ! Back-calculate the integral error to prevent windup
   anti_windup_gain = 0.1  ! Tunable parameter
   phys%feedback_integral_error_xpr = phys%feedback_integral_error_xpr + &
                                                 anti_windup_gain * (phys%impurity_concentrations(1) - control_signal)

   ! Update the integral error only if the output is not saturated
   IF (phys%impurity_concentrations(1) > 0.0) THEN
       phys%feedback_integral_error_xpr = phys%feedback_integral_error_xpr + (target_density - nli) * dt
   END IF

   ! Update the previous error
   phys%feedback_previous_error_xpr = target_density - nli
END SUBROUTINE adjust_impurity_concentration_feedback

SUBROUTINE adjust_recycling_feedback(target_density, nli)
   REAL*8, INTENT(IN) :: target_density, nli
   REAL*8 :: control_signal, anti_windup_gain, dt, derivative

   dt = feedback_timestep()
   derivative = feedback_derivative(target_density, nli, phys%feedback_derivative_history)

   IF (MPIvar%glob_id .EQ. 0) THEN
       WRITE(6,*) 'n_li = ', nli, ' [m^-2]'
       WRITE(6,*) 'n_litarget = ', target_density, '[m^-2]'
   END IF   

   ! Initialize integral error and previous error on the first timestep
   IF (time%it .EQ. 0) THEN
       phys%feedback_integral_error = 0.0
       phys%feedback_previous_error = target_density - nli
   END IF
   ! Print the impact of each part of the feedback on the control signal
   IF (MPIvar%glob_id .EQ. 0) THEN
      WRITE(6,*) 'Proportional impact: ', phys%feedback_propotional_gain * (target_density - nli)
      WRITE(6,*) 'Integral impact: ', phys%feedback_integral_gain * phys%feedback_integral_error
      WRITE(6,*) 'Derivative impact: ', phys%feedback_derivative_gain * derivative
   END IF
   ! Calculate the control signal
   control_signal = phys%Re + phys%feedback_propotional_gain * (target_density - nli) + &
                            phys%feedback_integral_gain * phys%feedback_integral_error + &
                            phys%feedback_derivative_gain * derivative
   
   ! Saturate the control signal
   phys%Re = MAX(control_signal, 0.0)

   ! Back-calculate the integral error to prevent windup
   anti_windup_gain = 0.1  ! Tunable parameter
   phys%feedback_integral_error = phys%feedback_integral_error + &
                                                 anti_windup_gain * (phys%Re - control_signal)

   ! Update the integral error only if the output is not saturated
   IF (phys%Re > 0.0) THEN
       phys%feedback_integral_error = phys%feedback_integral_error + (target_density - nli) * dt
   END IF

   ! Update the previous error
   phys%feedback_previous_error = target_density - nli
END SUBROUTINE adjust_recycling_feedback

END MODULE Magnetic_field

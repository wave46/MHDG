!************************************************************
! project: MHDG
! file: inout.f90
! date: 06/09/2016
! Module to load/save files
! in the code
!************************************************************

MODULE in_out
  USE input_files, ONLY: resolve_input_filename
  USE HDF5
  USE HDF5_io_module
  USE flux_surface_transport_data
  USE transport_models_1d
  USE build_provenance, ONLY: solver_git_commit, solver_git_dirty, solver_build_id
  USE balance_diagnostics, ONLY: balance_diag, balance_diagnostics_mode_name
  USE GLOBALS
  USE density_diagnostics_module, ONLY: density_diagnostics_available, save_density_diagnostics
  USE magnetic_field, ONLY: reconstruct_feedback_derivative_history, magnetic_input_position, uses_3d_field_grid, &
       save_feedback_chords
  USE MPI_OMP
  USE printutils
  USE magnetic_geometry_state, ONLY: magnetic_equilibrium, &
       magnetic_geometry_cache, poloidal_field_fit, &
       set_restart_geometry_reference, toroidal_current_from_flux, &
       toroidal_current_comparison
  USE magnetic_topology, ONLY: topology_limited, topology_lower_single_null, &
       lcfs_source_wall, lcfs_source_xpoint, magnetic_region_core, &
       magnetic_region_main_sol, magnetic_region_private_flux
#ifdef TEMPERATURE
  USE impurity_radiation_model, ONLY: get_impurity_cooling_limits
#endif
#if defined(NEUTRAL) && defined(TEMPERATURE)
  USE physics, ONLY: evaluate_neutral_flux_limiter_state
  USE neutral_flux_limiter, ONLY: neutral_flux_limiter_result_t
#endif
#if defined(NEUTRAL) && defined(TEMPERATURE) && defined(AMJUELSPLINES) && defined(EXPANDEDCX) && (defined(THERMALCX) || defined(AMJUELCX))
  USE physics, ONLY: neutral_rt, neutral_ne_floor, neutral_rydberg_energy_phys
#endif

  IMPLICIT NONE

CONTAINS

  !********************************
  ! Loads mesh from an hdf5 file
  ! external file
  !********************************
  SUBROUTINE load_mesh_serial_h5(fname)

    CHARACTER(LEN=*) :: fname
    CHARACTER(len=1000) :: fname_complete
    CHARACTER(10)  :: str
    REAL*8, PARAMETER::tol = 1e-6
    REAL*8 :: xmin
    INTEGER :: elemType, ndim, Nnodes, Nelems, Nnodesperelem, Nfaces
    INTEGER :: Nextfaces, Nnodesperface, IERR
    INTEGER(HID_T) :: file_id

    CALL resolve_input_filename(fname, '.h5', fname_complete, ierr)
    IF (ierr /= 0) THEN
       IF (MPIvar%glob_id == 0) WRITE(6,*) 'Mesh input file not found: ', TRIM(fname_complete)
       STOP 1
    ENDIF

    IF (utils%printint > 0) THEN
      IF(MPIvar%glob_id .EQ. 0) THEN
         PRINT *, 'Loading mesh.'
         PRINT *, '        '
       ENDIF
    ENDIF

    CALL HDF5_open(fname_complete, file_id, IERR)
    IF (IERR .NE. 0) THEN
       WRITE (6, *) "Error opening mesh file: ", fname_complete
       STOP
    ENDIF
    CALL HDF5_integer_reading(file_id, elemType, 'elemType', ierr)
    IF (IERR .NE. 0) THEN
       WRITE (6, *) "Error reading integer: elemType"
       STOP
    ENDIF
    CALL HDF5_integer_reading(file_id, Nfaces, 'Nfaces', ierr)
    IF (IERR .NE. 0) THEN
       WRITE (6, *) "Error reading integer: Nfaces"
       STOP
    ENDIF
    CALL HDF5_integer_reading(file_id, ndim, 'Ndim', ierr)
    IF (IERR .NE. 0) THEN
       WRITE (6, *) "Error reading integer: Ndim"
       STOP
    ENDIF
    CALL HDF5_integer_reading(file_id, Nnodes, 'Nnodes', ierr)
    IF (IERR .NE. 0) THEN
       WRITE (6, *) "Error reading integer: Nnodes"
       STOP
    ENDIF
    CALL HDF5_integer_reading(file_id, Nelems, 'Nelems', ierr)
    IF (IERR .NE. 0) THEN
       WRITE (6, *) "Error reading integer: Nelems"
       STOP
    ENDIF
    CALL HDF5_integer_reading(file_id, Nnodesperelem, 'Nnodesperelem', ierr)
    IF (IERR .NE. 0) THEN
       WRITE (6, *) "Error reading integer: Nnodesperelem"
       STOP
    ENDIF
    CALL HDF5_integer_reading(file_id, Nnodesperface, 'Nnodesperface', ierr)
    IF (IERR .NE. 0) THEN
       WRITE (6, *) "Error reading integer: Nnodesperface"
       STOP
    ENDIF
    CALL HDF5_integer_reading(file_id, Nextfaces, 'Nextfaces', ierr)
    IF (IERR .NE. 0) THEN
       WRITE (6, *) "Error reading integer: Nextfaces"
       STOP
    ENDIF

    ALLOCATE (Mesh%T(Nelems, Nnodesperelem))
    ALLOCATE (Mesh%X(Nnodes, ndim))
    ALLOCATE (Mesh%Tb(Nextfaces, Nnodesperface))
    ALLOCATE (Mesh%boundaryFlag(Nextfaces))

    CALL HDF5_array2D_reading_int(file_id, Mesh%T, 'T', ierr)
    IF (IERR .NE. 0) THEN
       WRITE (6, *) "Error reading mesh connectivity T"
       STOP
    ENDIF
    CALL HDF5_array2D_reading_int(file_id, Mesh%Tb, 'Tb', ierr)
    IF (IERR .NE. 0) THEN
       WRITE (6, *) "Error reading boundary connectivity Tb"
       STOP
    ENDIF
    CALL HDF5_array1D_reading_int(file_id, Mesh%boundaryFlag, 'boundaryFlag', ierr)
    IF (IERR .NE. 0) THEN
       WRITE (6, *) "Error reading boundaryFlag"
       STOP
    ENDIF
    CALL HDF5_array2D_reading(file_id, Mesh%X, 'X', ierr)
    IF (IERR .NE. 0) THEN
       WRITE (6, *) "Error reading coordinate matrix X"
       STOP
    ENDIF

    CALL HDF5_close(file_id)

    WRITE (6, *) "Readed mesh file: ", TRIM(ADJUSTL(fname_complete))

    Mesh%Ndim = ndim
    Mesh%Nnodes = Nnodes
    Mesh%Nelems = Nelems
    Mesh%Nnodesperelem = Nnodesperelem
    Mesh%Nnodesperface = Nnodesperface
    Mesh%elemType = elemType
    Mesh%Nextfaces = Nextfaces

    xmin = MINVAL(Mesh%X(:,1))

    ! Apply shift if axisymmetric case
    IF ((switch%axisym .AND. switch%testcase .GE. 60 .AND. switch%testcase .LT. 80) .OR. (switch%axisym .AND. xmin < tol)) THEN
       IF (MPIvar%glob_id .EQ. 0) THEN
          WRITE (6, *) "*** Applying translation in axisymmetric case!"
       ENDIF
       Mesh%X(:, 1) = Mesh%X(:, 1) + geom%R0
    END IF

    ! Apply length scale
    Mesh%X = Mesh%X/phys%lscale

    Mesh%xmax = MAXVAL(Mesh%X(:, 1))
    Mesh%xmin = MINVAL(Mesh%X(:, 1))
    Mesh%ymax = MAXVAL(Mesh%X(:, 2))
    Mesh%ymin = MINVAL(Mesh%X(:, 2))

    IF (utils%printint > 0) THEN
       IF (MPIvar%glob_id .EQ. 0) THEN
          IF (elemType == 0) THEN
             WRITE (str, '(A)') 'triangles'
          ELSEIF (elemType == 1) THEN
             WRITE (str, '(A)') 'quads'
          ELSEIF (elemType == 2) THEN
             WRITE (str, '(A)') 'thetra'
          ELSEIF (elemType == 3) THEN
             WRITE (str, '(A)') 'hexa'
          END IF
          WRITE (6, *) '*************************************************'
          WRITE (6, *) '*                    MESH                       *'
          WRITE (6, *) '*************************************************'
          WRITE (6, '(A,I18)') ' Number of dimensions:         ', ndim
          WRITE (6, '(A,A34)') ' Element type: ', TRIM(str)
          WRITE (6, '(A,I18)') ' Number of elements:           ', Nelems
          WRITE (6, '(A,I18)') ' Number of nodes:              ', Nnodes
          WRITE (6, '(A,I18)') ' Number of nodes per element:  ', Nnodesperelem
          WRITE (6, '(A,I18)') ' Number of nodes per face:     ', Nnodesperface
          WRITE (6, '(A,I18)') ' Number of exterior faces:     ', Nextfaces
          WRITE (6, *) ' '
          WRITE (6, *) ' '
          IF (utils%printint > 1) THEN
             WRITE (6, *) "Connectivity matrix T:"
             CALL displayMatrixInt(Mesh%T)
             WRITE (6, *) "Boundary connectivity matrix Tb:"
             CALL displayMatrixInt(Mesh%Tb)
          END IF
       ENDIF
    ENDIF

  ENDSUBROUTINE load_mesh_serial_h5

  SUBROUTINE load_mesh_h5(fname)

    CHARACTER(LEN=*) :: fname
    CHARACTER(len=1000) :: fname_complete
    CHARACTER(10)  :: str
    CHARACTER(70)  :: npr, nid
    REAL*8, PARAMETER::tol = 1e-6
    REAL*8 :: xmin
    INTEGER :: elemType, ndim, Nnodes, Nelems, Nnodesperelem
    INTEGER :: Nextfaces, Nnodesperface, IERR
    INTEGER(HID_T) :: file_id
#ifdef PARALL
    INTEGER :: ghfa, ghel, Nel_glob, Nfa_glob, Ndir_glob, Ngho_glob, Nfaces, Nnodes_glob
#endif
#ifdef TOR3D
    INTEGER :: i
#endif
#ifdef TOR3D
#ifdef PARALL
    IF (MPIvar%npol .GT. 1) THEN
       WRITE (nid, *) MPIvar%ipol
       WRITE (npr, *) MPIvar%npol
       fname_complete = TRIM(ADJUSTL(fname))//'_'//TRIM(ADJUSTL(nid))//'_'//TRIM(ADJUSTL(npr))//'.h5'
    ELSE
       fname_complete = TRIM(ADJUSTL(fname))//'.h5'
    END IF
#else
    fname_complete = TRIM(ADJUSTL(fname))//'.h5'
#endif
#else
    IF (MPIvar%glob_size .GT. 1) THEN
       WRITE (nid, *) MPIvar%glob_id + 1
       WRITE (npr, *) MPIvar%glob_size
       fname_complete = TRIM(ADJUSTL(fname))//'_'//TRIM(ADJUSTL(nid))//'_'//TRIM(ADJUSTL(npr))//'.h5'
    ELSE
       fname_complete = TRIM(ADJUSTL(fname))//'.h5'
    END IF
#endif
    IF (utils%printint > 0) THEN
       PRINT *, 'Loading mesh.'
       PRINT *, '        '
    ENDIF

    CALL HDF5_open(fname_complete, file_id, IERR)
    IF (IERR .NE. 0) THEN
       WRITE (6, *) "Error opening mesh file: ", fname_complete
       STOP
    ENDIF
    CALL HDF5_integer_reading(file_id, elemType, 'elemType', ierr)
    IF (IERR .NE. 0) THEN
       WRITE (6, *) "Error reading integer: elemType"
       STOP
    ENDIF
    CALL HDF5_integer_reading(file_id, ndim, 'Ndim', ierr)
    IF (IERR .NE. 0) THEN
       WRITE (6, *) "Error reading integer: Ndim"
       STOP
    ENDIF
    CALL HDF5_integer_reading(file_id, Nnodes, 'Nnodes', ierr)
    IF (IERR .NE. 0) THEN
       WRITE (6, *) "Error reading integer: Nnodes"
       STOP
    ENDIF
    CALL HDF5_integer_reading(file_id, Nelems, 'Nelems', ierr)
    IF (IERR .NE. 0) THEN
       WRITE (6, *) "Error reading integer: Nelems"
       STOP
    ENDIF
    CALL HDF5_integer_reading(file_id, Nnodesperelem, 'Nnodesperelem', ierr)
    IF (IERR .NE. 0) THEN
       WRITE (6, *) "Error reading integer: Nnodesperelem"
       STOP
    ENDIF
    CALL HDF5_integer_reading(file_id, Nnodesperface, 'Nnodesperface', ierr)
    IF (IERR .NE. 0) THEN
       WRITE (6, *) "Error reading integer: Nnodesperface"
       STOP
    ENDIF
    CALL HDF5_integer_reading(file_id, Nextfaces, 'Nextfaces', ierr)
    IF (IERR .NE. 0) THEN
       WRITE (6, *) "Error reading integer: Nextfaces"
       STOP
    ENDIF
#ifdef PARALL
    CALL HDF5_integer_reading(file_id, Nfaces, 'Nfaces', ierr)
    IF (IERR .NE. 0) THEN
       WRITE (6, *) "Error reading integer: Nfaces"
       STOP
    ENDIF
#endif
    ALLOCATE (Mesh%T(Nelems, Nnodesperelem))
    ALLOCATE (Mesh%X(Nnodes, ndim))
    ALLOCATE (Mesh%Tb(Nextfaces, Nnodesperface))
    ALLOCATE (Mesh%boundaryFlag(Nextfaces))
#ifdef PARALL
    ALLOCATE (Mesh%ghostFaces(Nfaces))
    ALLOCATE (Mesh%loc2glob_fa(Nfaces))
    ALLOCATE (Mesh%loc2glob_el(Nelems))
    ALLOCATE (Mesh%loc2glob_nodes(Nnodes))
    ALLOCATE (Mesh%ghostElems(Nelems))
#endif
    CALL HDF5_array2D_reading_int(file_id, Mesh%T, 'T', ierr)
    IF (IERR .NE. 0) THEN
       WRITE (6, *) "Error reading mesh connectivity T"
       STOP
    ENDIF
    CALL HDF5_array2D_reading_int(file_id, Mesh%Tb, 'Tb', ierr)
    IF (IERR .NE. 0) THEN
       WRITE (6, *) "Error reading boundary connectivity Tb"
       STOP
    ENDIF
    CALL HDF5_array1D_reading_int(file_id, Mesh%boundaryFlag, 'boundaryFlag', ierr)
    IF (IERR .NE. 0) THEN
       WRITE (6, *) "Error reading boundaryFlag"
       STOP
    ENDIF
    CALL HDF5_array2D_reading(file_id, Mesh%X, 'X', ierr)
    IF (IERR .NE. 0) THEN
       WRITE (6, *) "Error reading coordinate matrix X"
       STOP
    ENDIF
#ifdef PARALL
    CALL HDF5_array1D_reading_int(file_id, Mesh%loc2glob_fa, 'loc2glob_fa', ierr)
    IF (IERR .NE. 0) THEN
       WRITE (6, *) "Error reading loc2glob_fa"
       STOP
    ENDIF
    CALL HDF5_array1D_reading_int(file_id, Mesh%loc2glob_el, 'loc2glob_el', ierr)
    IF (IERR .NE. 0) THEN
       WRITE (6, *) "Error reading loc2glob_el"
       STOP
    ENDIF
    CALL HDF5_array1D_reading_int(file_id, Mesh%loc2glob_nodes, 'loc2glob_no', ierr)
    IF (IERR .NE. 0) THEN
       WRITE (6, *) "Error reading loc2glob_no"
       STOP
    ENDIF
    CALL HDF5_array1D_reading_int(file_id, Mesh%ghostFaces, 'ghostFaces', ierr)
    IF (IERR .NE. 0) THEN
       WRITE (6, *) "Error reading ghostFaces"
       STOP
    ENDIF
    CALL HDF5_array1D_reading_int(file_id, Mesh%ghostElems, 'ghostElems', ierr)
    IF (IERR .NE. 0) THEN
       WRITE (6, *) "Error reading ghostElems"
       STOP
    ENDIF
    ! Find the number of ghost faces
    ghfa = SUM(Mesh%ghostFaces)
    Mesh%nghostfaces = ghfa

    ! Find the number of ghost elements
    ghel = SUM(Mesh%ghostElems)
    Mesh%nghostElems = ghel

    ALLOCATE (Mesh%ghostflp(ghfa))
    ALLOCATE (Mesh%ghostpro(ghfa))
    ALLOCATE (Mesh%ghostloc(ghfa))
    CALL HDF5_array1D_reading_int(file_id, Mesh%ghostflp, 'ghostFlp', ierr)
    IF (IERR .NE. 0) THEN
       WRITE (6, *) "Error reading ghostFlp"
       STOP
    ENDIF
    CALL HDF5_array1D_reading_int(file_id, Mesh%ghostLoc, 'ghostLoc', ierr)
    IF (IERR .NE. 0) THEN
       WRITE (6, *) "Error reading ghostLoc"
       STOP
    ENDIF
    CALL HDF5_array1D_reading_int(file_id, Mesh%ghostPro, 'ghostPro', ierr)
    IF (IERR .NE. 0) THEN
       WRITE (6, *) "Error reading ghostPro"
       STOP
    ENDIF

#ifdef TOR3D
    IF (MPIvar%ntor > 1) THEN
       DO i = 1, SIZE(Mesh%ghostPro)
          IF (Mesh%ghostPro(i) .GT. -1) THEN
             Mesh%ghostPro(i) = Mesh%ghostPro(i) + (MPIvar%itor - 1)*MPIvar%npol
          ENDIF
       END DO
    ENDIF
    ALLOCATE (Mesh%ghelspro(ghel))
    ALLOCATE (Mesh%ghelsloc(ghel))
    CALL HDF5_array1D_reading_int(file_id, Mesh%ghelsLoc, 'ghelsLoc', ierr)
    IF (IERR .NE. 0) THEN
       WRITE (6, *) "Error reading ghelsLoc"
       STOP
    ENDIF
    CALL HDF5_array1D_reading_int(file_id, Mesh%ghelsPro, 'ghelsPro', ierr)
    IF (IERR .NE. 0) THEN
       WRITE (6, *) "Error reading ghelsPro"
       STOP
    ENDIF
    IF (MPIvar%ntor .GT. 1) THEN
       DO i = 1, SIZE(Mesh%ghelspro)
          IF (Mesh%ghelspro(i) .GT. -1) THEN
             Mesh%ghelsPro(i) = Mesh%ghelsPro(i) + (MPIvar%itor - 1)*MPIvar%npol
          END IF
       END DO
    END IF
#endif
#endif
    CALL HDF5_close(file_id)

    !************************************************************************
    !   CONFIRMATION MESSAGE FOR THE USER
    !************************************************************************
#ifdef PARALL
    CALL MPI_BARRIER(MPI_COMM_WORLD, ierr)
    WRITE (6, *) "Process: ", MPIvar%glob_id, "-- readed mesh file: ", TRIM(ADJUSTL(fname_complete))
#else
    WRITE (6, *) "Readed mesh file: ", TRIM(ADJUSTL(fname_complete))
#endif

#ifdef PARALL
    Mesh%Nextfaces_nogho = COUNT((Mesh%boundaryFlag .NE. 0) .AND. (Mesh%ghostFaces(Mesh%Nintfaces+1:SIZE(Mesh%ghostFaces)) .EQ. 0))
    Mesh%Nintfaces_nogho = COUNT(Mesh%ghostFaces(1:Mesh%Nintfaces) .EQ. 0)
    CALL MPI_ALLREDUCE(MAXVAL(Mesh%loc2glob_el), Nel_glob, 1, MPI_INTEGER, MPI_MAX, MPI_COMM_WORLD, ierr)
    CALL MPI_ALLREDUCE(MAXVAL(Mesh%loc2glob_fa), Nfa_glob, 1, MPI_INTEGER, MPI_MAX, MPI_COMM_WORLD, ierr)
    CALL MPI_ALLREDUCE(MAXVAL(Mesh%loc2glob_nodes), Nnodes_glob, 1, MPI_INTEGER, MPI_MAX, MPI_COMM_WORLD, ierr)
    CALL MPI_ALLREDUCE(Mesh%ndir, Ndir_glob, 1, MPI_INTEGER, MPI_SUM, MPI_COMM_WORLD, ierr)
    CALL MPI_ALLREDUCE(Mesh%nghostfaces, Ngho_glob, 1, MPI_INTEGER, MPI_SUM, MPI_COMM_WORLD, ierr)
    CALL MPI_ALLREDUCE(Mesh%Nextfaces_nogho, Mesh%Nextfaces_glob, 1, MPI_INTEGER, MPI_SUM, MPI_COMM_WORLD, ierr)
    CALL MPI_ALLREDUCE(Mesh%Nintfaces_nogho, Mesh%Nintfaces_glob, 1, MPI_INTEGER, MPI_SUM, MPI_COMM_WORLD, ierr)

    Mesh%Nel_glob = Nel_glob
    Mesh%Nfa_glob = Nfa_glob
    Mesh%Nno_glob = Nnodes_glob
    Mesh%Ndir_glob = Ndir_glob
    Mesh%Ngho_glob = Ngho_glob
#endif
    Mesh%Ndim = ndim
    Mesh%Nnodes = Nnodes
    Mesh%Nelems = Nelems
    Mesh%Nnodesperelem = Nnodesperelem
    Mesh%Nnodesperface = Nnodesperface
    Mesh%elemType = elemType
    Mesh%Nextfaces = Nextfaces

    xmin = MINVAL(Mesh%X(:,1))
#ifdef PARALL
    CALL MPI_ALLREDUCE(MPI_IN_PLACE, xmin, 1, MPI_REAL8, MPI_MIN, MPI_COMM_WORLD, ierr)
#endif
    ! Apply shift if axisymmetric case
    IF ((switch%axisym .AND. switch%testcase .GE. 60 .AND. switch%testcase .LT. 80) .OR. (switch%axisym .AND. xmin < tol)) THEN
       IF (MPIvar%glob_id .EQ. 0) THEN
          WRITE (6, *) "*** Applying translation in axisymmetric case!"
       ENDIF
       Mesh%X(:, 1) = Mesh%X(:, 1) + geom%R0
    END IF

    ! Apply length scale
    Mesh%X = Mesh%X/phys%lscale

    Mesh%xmax = MAXVAL(Mesh%X(:, 1))
    Mesh%xmin = MINVAL(Mesh%X(:, 1))
    Mesh%ymax = MAXVAL(Mesh%X(:, 2))
    Mesh%ymin = MINVAL(Mesh%X(:, 2))

#ifdef PARALL
    CALL MPI_ALLREDUCE(MPI_IN_PLACE, Mesh%xmax, 1, MPI_REAL8, MPI_MAX, MPI_COMM_WORLD, ierr)
    CALL MPI_ALLREDUCE(MPI_IN_PLACE, Mesh%ymax, 1, MPI_REAL8, MPI_MAX, MPI_COMM_WORLD, ierr)
    CALL MPI_ALLREDUCE(MPI_IN_PLACE, Mesh%xmin, 1, MPI_REAL8, MPI_MIN, MPI_COMM_WORLD, ierr)
    CALL MPI_ALLREDUCE(MPI_IN_PLACE, Mesh%ymin, 1, MPI_REAL8, MPI_MIN, MPI_COMM_WORLD, ierr)
#endif

    IF (utils%printint > 0) THEN
       IF (MPIvar%glob_id .EQ. 0) THEN
          IF (elemType == 0) THEN
             WRITE (str, '(A)') 'triangles'
          ELSEIF (elemType == 1) THEN
             WRITE (str, '(A)') 'quads'
          ELSEIF (elemType == 2) THEN
             WRITE (str, '(A)') 'thetra'
          ELSEIF (elemType == 3) THEN
             WRITE (str, '(A)') 'hexa'
          END IF
          WRITE (6, *) '*************************************************'
          WRITE (6, *) '*                    MESH                       *'
          WRITE (6, *) '*************************************************'
          WRITE (6, '(A,I18)') ' Number of dimensions:         ', ndim
          WRITE (6, '(A,A34)') ' Element type: ', TRIM(str)
          WRITE (6, '(A,I18)') ' Number of elements:           ', Nelems
          WRITE (6, '(A,I18)') ' Number of nodes:              ', Nnodes
          WRITE (6, '(A,I18)') ' Number of nodes per element:  ', Nnodesperelem
          WRITE (6, '(A,I18)') ' Number of nodes per face:     ', Nnodesperface
          WRITE (6, '(A,I18)') ' Number of exterior faces:     ', Nextfaces
          WRITE (6, *) ' '
          WRITE (6, *) ' '
          IF (utils%printint > 1) THEN
             WRITE (6, *) "Connectivity matrix T:"
             CALL displayMatrixInt(Mesh%T)
             WRITE (6, *) "Boundary connectivity matrix Tb:"
             CALL displayMatrixInt(Mesh%Tb)
          END IF
       ENDIF
    ENDIF

  ENDSUBROUTINE load_mesh_h5

  !**********************************************************************
  ! Save solution in HDF5 file format
  !**********************************************************************
  SUBROUTINE HDF5_save_solution(fname, keep_existing)

#ifdef PARALL
    USE communications, ONLY: gather_mesh, gather_additional, &
         gather_magnetic_field, gather_nodal_values, gather_magnetic_geometry
#ifdef TOR3D
    USE communications, ONLY: gather_solution_3d
#else
    USE communications, ONLY: gather_solution
#endif
#endif
    IMPLICIT NONE

    CHARACTER(LEN=*)        :: fname
    LOGICAL, OPTIONAL, INTENT(IN) :: keep_existing
    CHARACTER(:), ALLOCATABLE :: fname_complete
    INTEGER(HID_T)          :: file_id, group_id1
    INTEGER                 :: ierr

#ifdef PARALL
    INTEGER, POINTER        :: T_glob(:,:), Tb_glob(:,:), extfaces_glob(:,:), intfaces_glob(:,:), boundaryFlag_glob(:), periodic_faces_glob(:), F_glob(:,:), N_glob(:,:), face_info_glob(:,:), Tlin_glob(:,:), flag_elems_sc_glob(:)
    REAL*8, POINTER         :: u_tilde_glob(:), u_glob(:), q_glob(:), magnetic_psi_glob(:), magnetic_flux_glob(:), Jtor_glob(:), elemSize_glob(:), scdiff_nodes_glob(:,:)
    REAL*8, POINTER         :: X_glob(:,:), B_glob(:,:), Bperturb_glob(:,:)
    REAL*8, POINTER         :: rho_glob(:), topology_normal_glob(:, :)
    INTEGER, POINTER        :: topology_region_glob(:)
    REAL*8, POINTER         :: external_heating_ions_glob(:), external_heating_electrons_glob(:)

    NULLIFY(T_glob, Tb_glob, extfaces_glob, intfaces_glob, boundaryFlag_glob, periodic_faces_glob, F_glob, N_glob, face_info_glob, Tlin_glob, flag_elems_sc_glob)
    NULLIFY(u_tilde_glob, u_glob, q_glob, magnetic_psi_glob, magnetic_flux_glob, Jtor_glob, elemSize_glob, scdiff_nodes_glob)
    NULLIFY(X_glob, B_glob, Bperturb_glob)
    NULLIFY(rho_glob, topology_normal_glob, topology_region_glob)
    NULLIFY(external_heating_ions_glob, external_heating_electrons_glob)

#endif

    ! Output may follow a remesh/rollback before the next transport update.
    IF (switch%transport_1d) CALL transport_model_1d%prepare_diffusion_shapes()

    fname_complete = TRIM(ADJUSTL(fname))//'.h5'

#ifndef PARALL
    ! Create file
    CALL create_solution_file(fname_complete, file_id, ierr, keep_existing)

    ! Save simulation parameters
    CALL save_simulation_parameters()
    CALL save_build_provenance()

    ! save time iteration number
    IF (switch%steady .OR. switch%psdtime) THEN
       CALL HDF5_integer_saving(file_id,0,'it')
    ELSE
       CALL HDF5_integer_saving(file_id,time%it,'it')
    ENDIF

    ! save solution arrays
    CALL HDF5_group_create('solution', file_id, group_id1, ierr)
    CALL HDF5_array1D_saving(group_id1, sol%u, SIZE(sol%u), 'u')
    CALL HDF5_array1D_saving(group_id1, sol%u_tilde, SIZE(sol%u_tilde), 'u_tilde')
    CALL HDF5_array1D_saving(group_id1, sol%q, SIZE(sol%q), 'q')
    CALL HDF5_group_close(group_id1, ierr)

    CALL save_diagnostics(file_id, sol%u, sol%q, Mesh%T, phys%B)

    IF (switch%transport_1d) THEN
       CALL HDF5_group_create('transport_1d', file_id, group_id1, ierr)
       CALL fs_transport%write_hdf5(group_id1)
       CALL transport_model_1d%write_hdf5(group_id1)
       CALL HDF5_group_close(group_id1, ierr)
    END IF

    ! save magnetic field and Jtor arrays
    CALL HDF5_group_create('magnetic', file_id, group_id1, ierr)
    ! Save magnetic field
    CALL HDF5_array2D_saving(group_id1, phys%B, SIZE(phys%B, 1), SIZE(phys%B, 2), 'magnetic_field')
    ! Save normalized psi
    CALL HDF5_array1D_saving(group_id1, phys%magnetic_psi, SIZE(phys%magnetic_psi), 'magnetic_psi')
    IF (uses_3d_field_grid()) CALL HDF5_logical_saving(group_id1, .FALSE., 'normalized_flux_available')
    ! Save magnetic flux
    CALL HDF5_array1D_saving(group_id1, phys%magnetic_flux, SIZE(phys%magnetic_flux), 'magnetic_flux')
    ! Save toroidal current
    IF (switch%ohmicsrc) THEN
       CALL HDF5_array1D_saving(group_id1, phys%Jtor, SIZE(phys%Jtor), 'Jtor')
    ENDIF
    ! Save magnetic perturbation and related fields
    IF ((switch%rmp).OR.(switch%ripple)) THEN
       CALL HDF5_array2D_saving(group_id1, phys%Bperturb, SIZE(phys%Bperturb, 1), SIZE(phys%Bperturb, 2), 'magnetic_perturbation')
    ENDIF
    IF (switch%rmp) THEN
       CALL HDF5_array3D_saving(group_id1, magn%coils_rmp, SIZE(magn%coils_rmp, 1), SIZE(magn%coils_rmp, 2), SIZE(magn%coils_rmp, 3), 'coils_rmp')
    ENDIF
    IF (switch%ripple) THEN
       CALL HDF5_array2D_saving(group_id1, magn%coils_ripple, SIZE(magn%coils_ripple, 1), SIZE(magn%coils_ripple, 2), 'coils_ripple')
    ENDIF
    IF (magnetic_geometry_cache%is_initialized) THEN
       CALL save_magnetic_geometry(group_id1, magnetic_geometry_cache%nodal_rho, &
            magnetic_geometry_cache%nodal_normal, magnetic_geometry_cache%nodal_region)
    ENDIF
    CALL HDF5_group_close(group_id1, ierr)


    
    ! Save mesh related arrays
    CALL HDF5_group_create('mesh', file_id, group_id1, ierr)
    CALL save_poloidal_reference_element(group_id1)
    ! Save boundary structure
    CALL HDF5_array2D_saving_int(group_id1, Mesh%extfaces, SIZE(Mesh%extfaces, 1), SIZE(Mesh%extfaces, 2), 'extfaces')
    CALL HDF5_array1D_saving_int(group_id1, Mesh%boundaryFlag, SIZE(Mesh%boundaryFlag, 1), 'boundaryFlag')
    IF (switch%shockcp .EQ. 3) THEN
       CALL HDF5_array2D_saving(group_id1, Mesh%scdiff_nodes, SIZE(Mesh%scdiff_nodes, 1), SIZE(Mesh%scdiff_nodes, 2), 'scdiff_nodes')
    END IF
    CALL HDF5_integer_saving(group_id1,Mesh%Ndim,'Ndim')
    CALL HDF5_integer_saving(group_id1,Mesh%Nnodes,'Nnodes')
    CALL HDF5_integer_saving(group_id1,Mesh%Nnodesperelem,'Nnodesperelem')
    CALL HDF5_integer_saving(group_id1,Mesh%Nnodesperface,'Nnodesperface')
    CALL HDF5_integer_saving(group_id1,Mesh%Nelems,'Nelems')
    CALL HDF5_integer_saving(group_id1,Mesh%Nfaces,'Nfaces')
    CALL HDF5_integer_saving(group_id1,Mesh%Nextfaces,'Nextfaces')
    CALL HDF5_integer_saving(group_id1,Mesh%Nintfaces,'Nintfaces')
    CALL HDF5_integer_saving(group_id1,Mesh%elemType,'elemType')
    CALL HDF5_integer_saving(group_id1,Mesh%Ndir,'Ndir')
    CALL HDF5_integer_saving(group_id1,Mesh%ukf,'ukf')
    CALL HDF5_array2D_saving_int(group_id1,Mesh%T, SIZE(Mesh%T, 1), SIZE(Mesh%T, 2), 'T')
    CALL HDF5_array2D_saving_int(group_id1,Mesh%Tb, SIZE(Mesh%Tb, 1), SIZE(Mesh%Tb, 2), 'Tb')
    CALL HDF5_array2D_saving_int(group_id1,Mesh%Tlin, SIZE(Mesh%Tlin, 1), SIZE(Mesh%Tlin, 2), 'Tlin')
    CALL HDF5_array2D_saving_int(group_id1,Mesh%F, SIZE(Mesh%F,1),SIZE(Mesh%F,2), 'F')
    CALL HDF5_array2D_saving_int(group_id1,Mesh%N, SIZE(Mesh%N,1),SIZE(Mesh%N,2), 'N')
    IF(ALLOCATED(Mesh%faces)) THEN
       CALL HDF5_array3D_saving(group_id1,REAL(Mesh%faces), SIZE(Mesh%faces,1),SIZE(Mesh%faces,2),SIZE(Mesh%faces,3), 'faces')
    ENDIF
    CALL HDF5_array2D_saving_int(group_id1,Mesh%intfaces, SIZE(Mesh%intfaces,1),SIZE(Mesh%intfaces,2), 'intfaces')
    !call HDF5_array2D_saving_int(file_id,int(Mesh%flipface), SIZE(Mesh%flipface,1),SIZE(Mesh%flipface,2), 'flipface')
    !call HDF5_array2D_saving_logical(file_id,Mesh%Fdir, SIZE(Mesh%Fdir,1),SIZE(Mesh%Fdir,2), 'Fdir')
    IF(ALLOCATED(Mesh%periodic_faces)) THEN
       CALL HDF5_array1D_saving_int(group_id1,Mesh%periodic_faces, SIZE(Mesh%periodic_faces), 'periodic_faces')
    ENDIF
    IF(ALLOCATED(Mesh%Diric)) THEN
       CALL HDF5_array1D_saving_int(group_id1,Mesh%Diric, SIZE(Mesh%Diric), 'Diric')
    ENDIF
    IF(ALLOCATED(Mesh%numberbcs)) THEN
       CALL HDF5_array1D_saving_int(group_id1,Mesh%numberbcs, SIZE(Mesh%numberbcs), 'numberbcs')
    ENDIF
    CALL HDF5_array1D_saving(group_id1,Mesh%elemSize,SIZE(Mesh%elemSize), 'elemSize')
    CALL HDF5_array2D_saving(group_id1,Mesh%X*phys%lscale, SIZE(Mesh%X, 1), SIZE(Mesh%X, 2), 'X')
#ifdef TOR3D
    CALL HDF5_integer_saving(group_id1,Mesh%Nnodes_toroidal,'Nnodes_toroidal')
    CALL HDF5_array1D_saving(group_id1,Mesh%toroidal,SIZE(Mesh%toroidal), 'toroidal')
#endif
    IF(ALLOCATED(Mesh%flag_elems_sc)) THEN
       CALL HDF5_array1D_saving_int(group_id1,Mesh%flag_elems_sc,SIZE(Mesh%flag_elems_sc), 'flag_elems_sc')
    ENDIF
    IF(ALLOCATED(Mesh%scdiff_nodes)) THEN
       CALL HDF5_array2D_saving(group_id1,Mesh%scdiff_nodes,SIZE(Mesh%scdiff_nodes,1),SIZE(Mesh%scdiff_nodes,2), 'scdiff_nodes')
    ENDIF
    CALL HDF5_real_saving(group_id1, Mesh%xmax, 'xmax')
    CALL HDF5_real_saving(group_id1, Mesh%xmin, 'xmin')
    CALL HDF5_real_saving(group_id1, Mesh%ymax, 'ymax')
    CALL HDF5_real_saving(group_id1, Mesh%ymin, 'ymin')
    CALL HDF5_real_saving(group_id1, Mesh%puff_area, 'puff_area')
    CALL HDF5_real_saving(group_id1, Mesh%pump_area, 'pump_area')
    CALL HDF5_real_saving(group_id1, Mesh%core_area, 'core_area')
    CALL HDF5_group_close(group_id1, ierr)
    

#else

    ! gather solution, mesh and magnetic related arrays
#ifdef TOR3D
    CALL gather_solution_3d(Mesh, sol%u, sol%q, sol%u_tilde, u_glob, q_glob, u_tilde_glob)
#else
    CALL gather_solution(Mesh_in = Mesh, Nnodesperelem = Mesh%Nnodesperelem, Nnodesperface = Mesh%Nnodesperface, u_tilde_in = sol%u_tilde, u_in = sol%u, q_in = sol%q,  u_tilde_glob = u_tilde_glob, u_glob = u_glob, q_glob = q_glob)
#endif

    IF(switch%OhmicSrc) THEN
       IF ((switch%RMP) .OR. (switch%Ripple)) THEN
          CALL gather_magnetic_field(Mesh, B_glob, magnetic_flux_glob, magnetic_psi_glob, Bperturb_glob, Jtor_glob)
       ELSE
          CALL gather_magnetic_field(Mesh_in = Mesh, B_glob = B_glob, magnetic_flux_glob = magnetic_flux_glob, magnetic_psi_glob = magnetic_psi_glob, Jtor_glob = Jtor_glob)
       ENDIF
    ELSE
       IF ((switch%RMP) .OR. (switch%Ripple)) THEN
          CALL gather_magnetic_field(Mesh_in = Mesh, B_glob = B_glob, magnetic_flux_glob = magnetic_flux_glob, magnetic_psi_glob = magnetic_psi_glob, Bperturb_glob = Bperturb_glob)
       ELSE
          CALL gather_magnetic_field(Mesh_in = Mesh, B_glob = B_glob, magnetic_flux_glob = magnetic_flux_glob, magnetic_psi_glob = magnetic_psi_glob)
       ENDIF
    ENDIF

    IF (magnetic_geometry_cache%is_initialized) THEN
       CALL gather_magnetic_geometry(Mesh, rho_glob, topology_normal_glob, &
            topology_region_glob)
    ENDIF

    IF (switch%external_heating) THEN
      CALL gather_nodal_values(Mesh_in = Mesh, value_in=phys%external_heating_ions, value_glob=external_heating_ions_glob,allgather=.TRUE.)
      CALL gather_nodal_values(Mesh_in = Mesh, value_in=phys%external_heating_electrons, value_glob=external_heating_electrons_glob,allgather=.TRUE.)
    ENDIF

    
    IF ((switch%shockcp .NE. 0) .OR. (adapt%shockcp_adapt .NE. 0)) THEN
      CALL gather_mesh(Mesh, T_glob, X_glob, Tb_glob, F_glob, N_glob, intfaces_glob, extfaces_glob, boundaryFlag_glob, Tlin_glob, periodic_faces_glob, elemSize_glob, flag_elems_sc_glob, scdiff_nodes_glob)
    ELSE
      CALL gather_mesh(Mesh, T_glob, X_glob, Tb_glob, F_glob, N_glob, intfaces_glob, extfaces_glob, boundaryFlag_glob, Tlin_glob, periodic_faces_glob, elemSize_glob)
    ENDIF
    ! save to file
    IF (MPIvar%glob_id .EQ. 0) THEN

       CALL create_solution_file(fname_complete, file_id, ierr, keep_existing)

       IF (switch%steady .OR. switch%psdtime) THEN
          CALL HDF5_integer_saving(file_id,0,'it')
       ELSE
          CALL HDF5_integer_saving(file_id,time%it,'it')
       ENDIF

       ! Save simulation parameters
       CALL save_simulation_parameters()
       CALL save_build_provenance()

       CALL HDF5_group_create('solution', file_id, group_id1, ierr)
       CALL HDF5_array1D_saving(group_id1, u_tilde_glob, SIZE(u_tilde_glob), 'u_tilde')
       CALL HDF5_array1D_saving(group_id1, u_glob, SIZE(u_glob), 'u')
       CALL HDF5_array1D_saving(group_id1, q_glob, SIZE(q_glob), 'q')
       CALL HDF5_group_close(group_id1)

       CALL save_diagnostics(file_id, u_glob, q_glob, T_glob, B_glob)

       IF (switch%transport_1d) THEN
          CALL HDF5_group_create('transport_1d', file_id, group_id1, ierr)
          CALL fs_transport%write_hdf5(group_id1)
          CALL transport_model_1d%write_hdf5(group_id1)
          CALL HDF5_group_close(group_id1)
       END IF

      CALL HDF5_group_create('mesh', file_id, group_id1, ierr)
      CALL save_poloidal_reference_element(group_id1)
      CALL HDF5_integer_saving(group_id1,Mesh%Ndim,'Ndim')
      CALL HDF5_integer_saving(group_id1,Mesh%Nno_glob,'Nnodes')
      CALL HDF5_integer_saving(group_id1,Mesh%Nel_glob,'Nelems')
      CALL HDF5_integer_saving(group_id1,Mesh%Nfa_glob,'Nfaces')
      CALL HDF5_integer_saving(group_id1,Mesh%Nextfaces_glob,'Nextfaces')
      CALL HDF5_integer_saving(group_id1,Mesh%Nintfaces_glob,'Nintfaces')
      CALL HDF5_integer_saving(group_id1,Mesh%Ndir_glob,'Ndir')
      CALL HDF5_integer_saving(group_id1,Mesh%Nnodesperelem,'Nnodesperelem')
      CALL HDF5_integer_saving(group_id1,Mesh%Nnodesperface,'Nnodesperface')
      CALL HDF5_integer_saving(group_id1,Mesh%elemType,'elemType')
      ! these are already reduced in preprocess or load mesh
      CALL HDF5_real_saving(group_id1, Mesh%puff_area, 'puff_area')
      CALL HDF5_real_saving(group_id1, Mesh%pump_area, 'pump_area')
      CALL HDF5_real_saving(group_id1, Mesh%core_area, 'core_area')
      CALL HDF5_real_saving(group_id1, Mesh%xmax, 'xmax')
      CALL HDF5_real_saving(group_id1, Mesh%xmin, 'xmin')
      CALL HDF5_real_saving(group_id1, Mesh%ymax, 'ymax')
      CALL HDF5_real_saving(group_id1, Mesh%ymin, 'ymin')
      CALL HDF5_integer_saving(group_id1,Mesh%Nfa_glob,'ukf')

      CALL HDF5_array2D_saving_int(group_id1,T_glob, SIZE(T_glob, 1), SIZE(T_glob, 2), 'T')
      CALL HDF5_array2D_saving_int(group_id1,Tb_glob, SIZE(Tb_glob, 1), SIZE(Tb_glob, 2), 'Tb')
      CALL HDF5_array2D_saving(group_id1,X_glob*phys%lscale, SIZE(X_glob, 1), SIZE(X_glob, 2), 'X')

      !CALL HDF5_array1D_saving_int(file_id,Mesh%boundaryFlag, SIZE(Mesh%boundaryFlag), 'boundaryFlag')
      CALL HDF5_array2D_saving_int(group_id1,F_glob, SIZE(F_glob,1),SIZE(F_glob,2), 'F')
      CALL HDF5_array2D_saving_int(group_id1,N_glob, SIZE(N_glob,1),SIZE(N_glob,2), 'N')

      CALL HDF5_array1D_saving(group_id1,elemSize_glob,SIZE(elemSize_glob), 'elemSize')

      ! Save boundary structure
      CALL HDF5_array2D_saving_int(group_id1, extfaces_glob, SIZE(extfaces_glob, 1), SIZE(extfaces_glob, 2), 'extfaces')
      CALL HDF5_array2D_saving_int(group_id1, intfaces_glob, SIZE(intfaces_glob,1),SIZE(intfaces_glob,2), 'intfaces')
      CALL HDF5_array1D_saving_int(group_id1, boundaryFlag_glob, SIZE(boundaryFlag_glob, 1), 'boundaryFlag')

      IF(ALLOCATED(Mesh%periodic_faces)) THEN
         CALL HDF5_array1D_saving_int(group_id1,periodic_faces_glob, SIZE(periodic_faces_glob), 'periodic_faces')
      ENDIF
      IF(ASSOCIATED(Mesh%Tlin)) THEN
         CALL HDF5_array2D_saving_int(group_id1,Tlin_glob, SIZE(Tlin_glob, 1), SIZE(Tlin_glob, 2), 'Tlin')
      ENDIF
      IF(ALLOCATED(Mesh%flag_elems_sc)) THEN
        CALL HDF5_array1D_saving_int(group_id1,flag_elems_sc_glob,SIZE(flag_elems_sc_glob), 'flag_elems_sc')
      ENDIF
      IF(ALLOCATED(Mesh%scdiff_nodes)) THEN
        CALL HDF5_array2D_saving(group_id1,scdiff_nodes_glob,SIZE(scdiff_nodes_glob,1),SIZE(scdiff_nodes_glob,2), 'scdiff_nodes')
      ENDIF

#ifdef TOR3D
      CALL HDF5_integer_saving(group_id1,Mesh%Nnodes_toroidal,'Nnodes_toroidal')
      CALL HDF5_array1D_saving(group_id1,Mesh%toroidal,SIZE(Mesh%toroidal), 'toroidal')
#endif
      CALL HDF5_group_close(group_id1, ierr)
       

       CALL HDF5_group_create('magnetic', file_id, group_id1, ierr)
       IF (switch%rmp) THEN
          CALL HDF5_array3D_saving(group_id1, magn%coils_rmp, SIZE(magn%coils_rmp, 1), SIZE(magn%coils_rmp, 2), SIZE(magn%coils_rmp, 3), 'coils_rmp')
       ENDIF
       IF (switch%ripple) THEN
          CALL HDF5_array2D_saving(group_id1, magn%coils_ripple, SIZE(magn%coils_ripple, 1), SIZE(magn%coils_ripple, 2), 'coils_ripple')
       ENDIF
       ! Save magnetic field
       CALL HDF5_array2D_saving(group_id1, B_glob, SIZE(B_glob, 1), SIZE(B_glob, 2), 'magnetic_field')
       ! Save magnetic flux
       CALL HDF5_array1D_saving(group_id1, magnetic_flux_glob, SIZE(magnetic_flux_glob), 'magnetic_flux')
       ! Save normalized psi
       CALL HDF5_array1D_saving(group_id1, magnetic_psi_glob, SIZE(magnetic_psi_glob), 'magnetic_psi')
       IF (uses_3d_field_grid()) CALL HDF5_logical_saving(group_id1, .FALSE., 'normalized_flux_available')
       ! Save toroidal current
       IF (switch%ohmicsrc) THEN
          CALL HDF5_array1D_saving(group_id1, Jtor_glob, SIZE(Jtor_glob), 'Jtor')
       ENDIF
       ! Save magnetic perturbation and related fields
       IF ((switch%rmp).OR.(switch%ripple)) THEN
          CALL HDF5_array2D_saving(group_id1, Bperturb_glob, SIZE(Bperturb_glob, 1), SIZE(Bperturb_glob, 2), 'magnetic_perturbation')
       ENDIF

       IF (switch%shockcp .EQ. 3) THEN
          CALL HDF5_array2D_saving(group_id1, scdiff_nodes_glob, SIZE(scdiff_nodes_glob, 1), SIZE(scdiff_nodes_glob, 2), 'scdiff_nodes')
       END IF
       IF (magnetic_geometry_cache%is_initialized) THEN
          CALL save_magnetic_geometry(group_id1, rho_glob, &
               topology_normal_glob, topology_region_glob)
       ENDIF
       CALL HDF5_group_close(group_id1, ierr)

    END IF
    IF (ASSOCIATED(T_glob)) THEN
      DEALLOCATE(T_glob, Tb_glob, extfaces_glob, intfaces_glob, boundaryFlag_glob, periodic_faces_glob, F_glob, N_glob, Tlin_glob)
      DEALLOCATE(u_tilde_glob, u_glob, q_glob, magnetic_psi_glob, magnetic_flux_glob, elemSize_glob, X_glob, B_glob)      
      NULLIFY(T_glob, Tb_glob, extfaces_glob, intfaces_glob, boundaryFlag_glob, periodic_faces_glob, F_glob, N_glob, Tlin_glob)
      NULLIFY(u_tilde_glob, u_glob, q_glob, magnetic_psi_glob, magnetic_flux_glob, elemSize_glob, X_glob, B_glob)
    ENDIF
    IF (ASSOCIATED(external_heating_ions_glob)) THEN
      DEALLOCATE(external_heating_ions_glob, external_heating_electrons_glob)
      NULLIFY(external_heating_ions_glob, external_heating_electrons_glob)
    ENDIF

    IF(ASSOCIATED(Jtor_glob)) THEN
      DEALLOCATE(Jtor_glob)
      NULLIFY(Jtor_glob)
    ENDIF
    IF(ASSOCIATED(Bperturb_glob)) THEN
      DEALLOCATE(Bperturb_glob)
      NULLIFY(Bperturb_glob)
    ENDIF
    IF(ASSOCIATED(flag_elems_sc_glob)) THEN
      DEALLOCATE(flag_elems_sc_glob)
      NULLIFY(flag_elems_sc_glob)
    ENDIF
    IF(ASSOCIATED(scdiff_nodes_glob)) THEN
      DEALLOCATE(scdiff_nodes_glob)
      NULLIFY(scdiff_nodes_glob)
    ENDIF
    IF (ASSOCIATED(rho_glob)) THEN
       DEALLOCATE(rho_glob, topology_normal_glob, topology_region_glob)
       NULLIFY(rho_glob, topology_normal_glob, topology_region_glob)
    ENDIF
#endif

  IF(MPIvar%glob_id .eq. 0) THEN
    CALL HDF5_close(file_id)
    ! Message to confirm succesful creation and filling of file
    PRINT *, 'Output written to file ', TRIM(ADJUSTL(fname_complete))
    PRINT *, '        '
  ENDIF
  CONTAINS

    SUBROUTINE save_poloidal_reference_element(mesh_group_id)
      INTEGER(HID_T), INTENT(IN) :: mesh_group_id
      INTEGER(HID_T) :: reference_id
      INTEGER :: ierr_local

      CALL HDF5_group_create('reference_element', mesh_group_id, reference_id, ierr_local)
      CALL HDF5_integer_saving(reference_id, 1, 'schema_version')
      CALL HDF5_integer_saving(reference_id, refElPol%Ndeg, 'degree')

      CALL HDF5_array2D_saving(reference_id, refElPol%coord2d, refElPol%Nnodes2D, 2, 'nodes')
      CALL HDF5_array1D_saving(reference_id, refElPol%coord1d, refElPol%Nnodes1D, 'edge_nodes')
      CALL HDF5_array2D_saving_int(reference_id, refElPol%face_nodes, refElPol%Nfaces, &
           refElPol%Nfacenodes, 'face_nodes')

      ! The quadrilateral basis rows use a different ordering from gauss_points2D.
      CALL HDF5_array2D_saving(reference_id, MATMUL(refElPol%N2D, refElPol%coord2d), &
           refElPol%NGauss2D, 2, 'gauss_points')
      CALL HDF5_array1D_saving(reference_id, refElPol%gauss_weights2D, refElPol%NGauss2D, 'gauss_weights')
      CALL HDF5_array2D_saving(reference_id, refElPol%N2D, refElPol%NGauss2D, &
           refElPol%Nnodes2D, 'shape')
      CALL HDF5_array2D_saving(reference_id, refElPol%Nxi2D, refElPol%NGauss2D, &
           refElPol%Nnodes2D, 'shape_xi')
      CALL HDF5_array2D_saving(reference_id, refElPol%Neta2D, refElPol%NGauss2D, &
           refElPol%Nnodes2D, 'shape_eta')

      CALL HDF5_array1D_saving(reference_id, refElPol%gauss_points1D, refElPol%NGauss1D, 'edge_gauss_points')
      CALL HDF5_array1D_saving(reference_id, refElPol%gauss_weights1D, refElPol%NGauss1D, 'edge_gauss_weights')
      CALL HDF5_array2D_saving(reference_id, refElPol%N1D, refElPol%NGauss1D, refElPol%Nnodes1D, 'edge_shape')
      CALL HDF5_array2D_saving(reference_id, refElPol%Nxi1D, refElPol%NGauss1D, refElPol%Nnodes1D, 'edge_shape_xi')
      CALL HDF5_group_close(reference_id, ierr_local)
    END SUBROUTINE save_poloidal_reference_element

    SUBROUTINE save_diagnostics(parent_id, u_values, q_values, connectivity, &
         &magnetic_field)
      INTEGER(HID_T), INTENT(IN) :: parent_id
      REAL*8, INTENT(IN) :: u_values(:), q_values(:)
      INTEGER, INTENT(IN) :: connectivity(:, :)
      REAL*8, INTENT(IN) :: magnetic_field(:, :)
      INTEGER(HID_T) :: diagnostics_id
      INTEGER :: ierr_local
      LOGICAL :: diagnostics_enabled

      diagnostics_enabled = balance_diag%has_values()
      diagnostics_enabled = diagnostics_enabled .OR. (utils%line_integrated_density_diagnostics .AND. density_diagnostics_available)
#if defined(NEUTRAL) && defined(TEMPERATURE)
      diagnostics_enabled = diagnostics_enabled .OR. &
           &switch%neutral_flux_limiter_save_diagnostics
#endif
      IF (.NOT. diagnostics_enabled) RETURN

      CALL HDF5_group_create('diagnostics', parent_id, diagnostics_id, &
           &ierr_local)
      CALL balance_diag%write_hdf5(diagnostics_id)
      CALL save_density_diagnostics(diagnostics_id)
#if defined(NEUTRAL) && defined(TEMPERATURE)
      IF (switch%neutral_flux_limiter_save_diagnostics) THEN
         CALL save_neutral_flux_limiter_diagnostics(diagnostics_id, u_values, &
              &q_values, connectivity, magnetic_field)
      ENDIF
#endif
      CALL HDF5_group_close(diagnostics_id, ierr_local)
    END SUBROUTINE save_diagnostics

#if defined(NEUTRAL) && defined(TEMPERATURE)
    SUBROUTINE save_neutral_flux_limiter_diagnostics(diagnostics_id, u_values, &
         &q_values, connectivity, magnetic_field)
      INTEGER(HID_T), INTENT(IN) :: diagnostics_id
      REAL*8, INTENT(IN) :: u_values(:), q_values(:)
      INTEGER, INTENT(IN) :: connectivity(:, :)
      REAL*8, INTENT(IN) :: magnetic_field(:, :)
      TYPE(neutral_flux_limiter_result_t) :: limiter_result
      INTEGER(HID_T) :: limiter_id, fields_id
      INTEGER :: iel, inode, field_index, u_index, q_index, node, ierr_local
      INTEGER :: nelems, nodes_per_element, poloidal_nodes, sectors, toroidal_nodes
      INTEGER :: sector, toroidal_node, node_offset, state_nodes
      REAL*8 :: dnn, magnetic_norm
      REAL*8 :: u_local(simpar%Neq), q_local(simpar%Ndim*simpar%Neq)
      REAL*8 :: magnetic_direction(simpar%Ndim)
      REAL*8, ALLOCATABLE :: dnn_field(:), phi_field(:)
      REAL*8, ALLOCATABLE :: unlimited_norm_field(:), cap_field(:)

      nelems = SIZE(connectivity, 1)
      nodes_per_element = SIZE(connectivity, 2)
      poloidal_nodes = SIZE(magnetic_field, 1)
      sectors = 1
      toroidal_nodes = 1
#ifdef TOR3D
      sectors = numer%ntor
      toroidal_nodes = refElTor%Nnodes1D
      poloidal_nodes = poloidal_nodes/Mesh%Nnodes_toroidal
#endif
      state_nodes = nelems*nodes_per_element*sectors*toroidal_nodes
      ALLOCATE(dnn_field(state_nodes), phi_field(state_nodes), &
           &unlimited_norm_field(state_nodes), cap_field(state_nodes))

      ! Follow the checkpoint's prism ordering. Magnetic planes share the node
      ! on a sector interface, while the elemental solution keeps both copies.
      field_index = 0
      DO sector = 1, sectors
         DO iel = 1, nelems
            DO toroidal_node = 1, toroidal_nodes
               node_offset = ((sector - 1)*(toroidal_nodes - 1) + toroidal_node - 1)*poloidal_nodes
               DO inode = 1, nodes_per_element
                  field_index = field_index + 1
                  u_index = 1 + (field_index - 1)*simpar%Neq
                  q_index = 1 + (field_index - 1)*simpar%Ndim*simpar%Neq
                  node = connectivity(iel, inode) + node_offset
                  u_local = u_values(u_index:u_index + simpar%Neq - 1)
                  q_local = q_values(q_index:q_index + simpar%Ndim*simpar%Neq - 1)
                  magnetic_norm = SQRT(SUM(magnetic_field(node, :)**2))
                  magnetic_direction = magnetic_field(node, 1:simpar%Ndim)/magnetic_norm

                  CALL evaluate_neutral_flux_limiter_state(u_local, q_local, &
                       &magnetic_direction, dnn, limiter_result)
                  dnn_field(field_index) = dnn
                  phi_field(field_index) = limiter_result%phi
                  unlimited_norm_field(field_index) = limiter_result%unlimited_flux_norm
                  cap_field(field_index) = limiter_result%flux_cap
               ENDDO
            ENDDO
         ENDDO
      ENDDO

      CALL HDF5_group_create('neutral_flux_limiter', diagnostics_id, &
           &limiter_id, ierr_local)
      CALL HDF5_group_create('fields', limiter_id, fields_id, ierr_local)
      CALL HDF5_array1D_saving(fields_id, dnn_field, SIZE(dnn_field), 'dnn')
      CALL HDF5_array1D_saving(fields_id, phi_field, SIZE(phi_field), 'phi')
      CALL HDF5_array1D_saving(fields_id, unlimited_norm_field, &
           &SIZE(unlimited_norm_field), 'gamma_unlimited_norm')
      CALL HDF5_array1D_saving(fields_id, cap_field, SIZE(cap_field), &
           &'gamma_cap')
      CALL HDF5_group_close(fields_id, ierr_local)
      CALL HDF5_group_close(limiter_id, ierr_local)
      DEALLOCATE(dnn_field, phi_field, unlimited_norm_field, cap_field)
    END SUBROUTINE save_neutral_flux_limiter_diagnostics
#endif

    SUBROUTINE save_magnetic_geometry(magnetic_group_id, rho, normal, region)
      INTEGER(HID_T), INTENT(IN) :: magnetic_group_id
      REAL*8, INTENT(IN) :: rho(:), normal(:, :)
      INTEGER, INTENT(IN) :: region(:)
      REAL*8 :: point(2)
      REAL*8, ALLOCATABLE :: lcfs_contour(:, :)
      CHARACTER(LEN=32) :: topology_name, source_name, jtor_source_name

      SELECT CASE (magnetic_equilibrium%topology_kind)
      CASE (topology_limited)
         topology_name = 'limited'
      CASE (topology_lower_single_null)
         topology_name = 'lower_single_null'
      CASE DEFAULT
         topology_name = 'unknown'
      END SELECT
      SELECT CASE (magnetic_equilibrium%lcfs_source)
      CASE (lcfs_source_wall)
         source_name = 'wall_contact'
      CASE (lcfs_source_xpoint)
         source_name = 'x_point'
      CASE DEFAULT
         source_name = 'unknown'
      END SELECT
      IF (.NOT. switch%ohmicsrc) THEN
         jtor_source_name = 'disabled'
      ELSEIF (toroidal_current_from_flux) THEN
         jtor_source_name = 'bicubic_psi'
      ELSE
         jtor_source_name = 'stored_hdf5'
      ENDIF

      CALL HDF5_real_saving(magnetic_group_id, magnetic_equilibrium%psi_lcfs, &
           'psiSep')
      CALL HDF5_real_saving(magnetic_group_id, magnetic_equilibrium%psi_sep_input, &
           'psiSep_input')
      CALL HDF5_real_saving(magnetic_group_id, magnetic_equilibrium%psi_axis, &
           'psi_axis')
      CALL HDF5_string_saving(magnetic_group_id, TRIM(topology_name), 'topology')
      CALL HDF5_integer_saving(magnetic_group_id, &
           magnetic_equilibrium%topology_kind, 'topology_id')
      CALL HDF5_string_saving(magnetic_group_id, TRIM(source_name), 'lcfs_source')
      CALL HDF5_integer_saving(magnetic_group_id, &
           magnetic_equilibrium%lcfs_source, 'lcfs_source_id')

      point = (/magnetic_equilibrium%r_axis, magnetic_equilibrium%z_axis/)*phys%lscale
      CALL HDF5_array1D_saving(magnetic_group_id, point, 2, 'axis')
      CALL HDF5_real_saving(magnetic_group_id, point(1), 'r_axis')
      CALL HDF5_real_saving(magnetic_group_id, point(2), 'z_axis')
      point = (/magnetic_equilibrium%r_wall_contact, &
           magnetic_equilibrium%z_wall_contact/)*phys%lscale
      CALL HDF5_array1D_saving(magnetic_group_id, point, 2, 'wall_contact')
      point = (/magnetic_equilibrium%r_xpoint, &
           magnetic_equilibrium%z_xpoint/)*phys%lscale
      CALL HDF5_array1D_saving(magnetic_group_id, point, 2, 'x_point')
      CALL HDF5_real_saving(magnetic_group_id, &
           magnetic_equilibrium%a_minor*phys%lscale, 'a_minor')

      ALLOCATE(lcfs_contour(SIZE(magnetic_equilibrium%lcfs_r), 2))
      lcfs_contour(:, 1) = magnetic_equilibrium%lcfs_r*phys%lscale
      lcfs_contour(:, 2) = magnetic_equilibrium%lcfs_z*phys%lscale
      CALL HDF5_array2D_saving(magnetic_group_id, lcfs_contour, &
           SIZE(lcfs_contour, 1), 2, 'lcfs_contour')
      DEALLOCATE(lcfs_contour)

      CALL HDF5_array1D_saving(magnetic_group_id, rho, SIZE(rho), 'rho_pol_norm')
      CALL HDF5_array2D_saving(magnetic_group_id, normal, SIZE(normal, 1), 2, &
           'topology_normal')
      CALL HDF5_array1D_saving_int(magnetic_group_id, region, SIZE(region), &
           'topology_region')
      CALL HDF5_integer_saving(magnetic_group_id, magnetic_region_core, &
           'region_id_core')
      CALL HDF5_integer_saving(magnetic_group_id, magnetic_region_main_sol, &
           'region_id_main_sol')
      CALL HDF5_integer_saving(magnetic_group_id, magnetic_region_private_flux, &
           'region_id_private_flux')

      CALL HDF5_logical_saving(magnetic_group_id, input%compute_from_flux, &
           'compute_from_flux')
      CALL HDF5_logical_saving(magnetic_group_id, input%field_direction_from_element_flux, 'field_direction_from_element_flux')
      CALL HDF5_logical_saving(magnetic_group_id, poloidal_field_fit%is_valid, &
           'field_fit_valid')
      CALL HDF5_logical_saving(magnetic_group_id, poloidal_field_fit%full_grid_fallback, &
           'field_fit_full_grid_fallback')
      CALL HDF5_real_saving(magnetic_group_id, poloidal_field_fit%alpha, &
           'field_fit_alpha')
      CALL HDF5_real_saving(magnetic_group_id, poloidal_field_fit%relative_rms, &
           'field_fit_relative_rms')
      CALL HDF5_real_saving(magnetic_group_id, poloidal_field_fit%applied_alpha, &
           'field_applied_alpha')
      CALL HDF5_real_saving(magnetic_group_id, &
           poloidal_field_fit%applied_relative_rms, 'field_applied_relative_rms')
      CALL HDF5_real_saving(magnetic_group_id, &
           poloidal_field_fit%canonical_relative_difference, &
           'field_alpha_canonical_relative_difference')
      CALL HDF5_integer_saving(magnetic_group_id, &
           poloidal_field_fit%convention_id, 'field_alpha_convention_id')
      CALL HDF5_integer_saving(magnetic_group_id, poloidal_field_fit%sample_count, &
           'field_fit_sample_count')
      CALL HDF5_logical_saving(magnetic_group_id, toroidal_current_from_flux, &
           'jtor_from_flux')
      CALL HDF5_string_saving(magnetic_group_id, TRIM(jtor_source_name), &
           'jtor_source')
      CALL HDF5_logical_saving(magnetic_group_id, &
           toroidal_current_comparison%is_valid, 'jtor_comparison_valid')
      CALL HDF5_integer_saving(magnetic_group_id, &
           toroidal_current_comparison%applied_sign, 'jtor_applied_sign')
      CALL HDF5_real_saving(magnetic_group_id, &
           toroidal_current_comparison%alpha, 'jtor_fit_alpha')
      CALL HDF5_real_saving(magnetic_group_id, &
           toroidal_current_comparison%applied_alpha, 'jtor_applied_alpha')
      CALL HDF5_real_saving(magnetic_group_id, &
           toroidal_current_comparison%core_raw_relative_l2, &
           'jtor_core_raw_relative_l2')
      CALL HDF5_real_saving(magnetic_group_id, &
           toroidal_current_comparison%core_relative_l2, &
           'jtor_core_relative_l2')
      CALL HDF5_real_saving(magnetic_group_id, &
           toroidal_current_comparison%core_norm_ratio, &
           'jtor_core_norm_ratio')
      CALL HDF5_real_saving(magnetic_group_id, &
           toroidal_current_comparison%core_best_scale, &
           'jtor_core_best_scale')
      CALL HDF5_real_saving(magnetic_group_id, &
           toroidal_current_comparison%stored_outside_core_relative_l2, &
           'jtor_stored_outside_core_relative_l2')
      CALL HDF5_integer_saving(magnetic_group_id, &
           toroidal_current_comparison%core_sample_count, &
           'jtor_comparison_core_sample_count')
      CALL HDF5_integer_saving(magnetic_group_id, &
           toroidal_current_comparison%outside_sample_count, &
           'jtor_comparison_outside_sample_count')
      CALL HDF5_integer_saving(magnetic_group_id, magnetic_equilibrium%generation, &
           'equilibrium_generation')
      CALL HDF5_integer_saving(magnetic_group_id, magnetic_geometry_cache%generation, &
           'cache_generation')
    END SUBROUTINE save_magnetic_geometry

    !**********************************************************************
    ! Save the identity of the executable that produced this solution
    !**********************************************************************
    SUBROUTINE save_build_provenance()
      INTEGER(HID_T) :: provenance_group_id

      CALL HDF5_group_create('provenance', file_id, provenance_group_id, ierr)
      CALL HDF5_string_saving(provenance_group_id, solver_git_commit, 'git_commit')
      CALL HDF5_logical_saving(provenance_group_id, solver_git_dirty, 'git_dirty')
      CALL HDF5_string_saving(provenance_group_id, solver_build_id, 'build_id')
      CALL HDF5_group_close(provenance_group_id, ierr)
    END SUBROUTINE save_build_provenance

    !**********************************************************************
    ! Save simulation parameters
    !**********************************************************************
    SUBROUTINE save_simulation_parameters()
      INTEGER(HID_T) :: group_id1, group_id2
#ifdef TEMPERATURE
      REAL*8 :: impurity_temperature_limits(2), impurity_log_rate_limits(2)
#endif

      INTEGER(HID_T) :: boundary_group_id
      INTEGER :: tag
      CHARACTER(LEN=16) :: tag_name

      ! Create simulation parameters group
      CALL HDF5_group_create('simulation_parameters', file_id, group_id1, ierr)
      ! Save model definition
      CALL HDF5_string_saving(group_id1, simpar%model, 'model')
      ! Save Ndim and Neq
      CALL HDF5_integer_saving(group_id1, simpar%Ndim, 'Ndim')
      CALL HDF5_integer_saving(group_id1, simpar%Neq, 'Neq')
      ! Create adimensionalization subgroup
      CALL HDF5_group_create('adimensionalization', group_id1, group_id2, ierr)
      ! Save adimensionalization
      CALL HDF5_string_saving(group_id2, simpar%refval_time_dimensions, 'time_scale_dimensions')
      CALL HDF5_string_saving(group_id2, simpar%refval_mass_dimensions, 'mass_scale_dimensions')
      CALL HDF5_string_saving(group_id2, simpar%refval_length_dimensions, 'length_scale_dimensions')
      CALL HDF5_string_saving(group_id2, simpar%refval_temperature_dimensions, 'temperature_scale_dimensions')
      CALL HDF5_string_saving(group_id2, simpar%refval_density_dimensions, 'density_scale_dimensions')
      CALL HDF5_string_saving(group_id2, simpar%refval_neutral_dimensions, 'density_neutral_dimensions')
#ifdef KEQUATION
      CALL HDF5_string_saving(group_id2, simpar%refval_k_dimensions, 'density_k_dimensions')
#endif
      CALL HDF5_string_saving(group_id2, simpar%refval_speed_dimensions, 'speed_scale_dimensions')
      CALL HDF5_string_saving(group_id2, simpar%refval_potential_dimensions, 'potential_scale_dimensions')
      CALL HDF5_string_saving(group_id2, simpar%refval_vorticity_dimensions, 'vorticity_scale_dimensions')
      CALL HDF5_string_saving(group_id2, simpar%refval_magfield_dimensions, 'magfield_scale_dimensions')
      CALL HDF5_string_saving(group_id2, simpar%refval_current_dimensions, 'current_scale_dimensions')
      CALL HDF5_string_saving(group_id2, simpar%refval_diffusion_dimensions, 'diffusion_scale_dimensions')
      CALL HDF5_string_saving(group_id2, simpar%refval_momentum_dimensions, 'momentum_scale_dimensions')
      CALL HDF5_string_saving(group_id2, simpar%refval_specpress_dimensions, 'specific_pressure_scale_dimensions')
      CALL HDF5_string_saving(group_id2, simpar%refval_specenergy_dimensions, 'specific_energy_scale_dimensions')
      CALL HDF5_string_saving(group_id2, simpar%refval_specenergydens_dimensions, 'specific_energy_density_scale_dimensions')
      CALL HDF5_real_saving(group_id2, simpar%refval_length, 'length_scale')
      CALL HDF5_real_saving(group_id2, simpar%refval_time, 'time_scale')
      CALL HDF5_real_saving(group_id2, simpar%refval_mass, 'mass_scale')
      CALL HDF5_real_saving(group_id2, simpar%refval_temperature, 'temperature_scale')
      CALL HDF5_real_saving(group_id2, simpar%refval_density, 'density_scale')
      CALL HDF5_real_saving(group_id2, simpar%refval_neutral, 'neutral_scale')
#ifdef KEQUATION
      CALL HDF5_real_saving(group_id2, simpar%refval_k, 'k_scale')
#endif
      CALL HDF5_real_saving(group_id2, simpar%refval_speed, 'speed_scale')
      CALL HDF5_real_saving(group_id2, simpar%refval_potential, 'potential_scale')
      CALL HDF5_real_saving(group_id2, simpar%refval_vorticity, 'vorticity_scale')
      CALL HDF5_real_saving(group_id2, simpar%refval_magfield, 'magfield_scale')
      CALL HDF5_real_saving(group_id2, simpar%refval_current, 'current_scale')
      CALL HDF5_real_saving(group_id2, simpar%refval_diffusion, 'diffusion_scale')
      CALL HDF5_real_saving(group_id2, simpar%refval_momentum, 'momentum_scale')
      CALL HDF5_real_saving(group_id2, simpar%refval_specpress, 'specific_pressure_scale')
      CALL HDF5_real_saving(group_id2, simpar%refval_specenergy, 'specific_energy_scale')
      CALL HDF5_real_saving(group_id2, simpar%refval_specenergydens, 'specific_energy_density_scale')
      CALL HDF5_array1d_saving(group_id2, simpar%physvar_refval, phys%npv, 'reference_values_physical_variables')
      CALL HDF5_array1d_saving(group_id2, simpar%consvar_refval, phys%Neq, 'reference_values_conservative_variables')
      CALL HDF5_group_close(group_id2, ierr)
      ! Close group adimensionalization

      ! Create physics parameters group
      CALL HDF5_group_create('physics', group_id1, group_id2, ierr)
#if defined(NEUTRAL) && defined(TEMPERATURE) && defined(AMJUELSPLINES) && defined(EXPANDEDCX) && (defined(THERMALCX) || defined(AMJUELCX))
      CALL save_hydrogen_rates(group_id2)
#endif
      IF (phys%initial_state%active) &
           CALL save_prescribed_state(group_id2, 'initial_state', phys%initial_state, phys%initial_flux_gaussian_width)
      IF (ANY(phys%weak_boundary_state%active)) THEN
         CALL HDF5_group_create('weak_boundary_state', group_id2, boundary_group_id, ierr)
         DO tag = 1, SIZE(phys%weak_boundary_state)
            IF (.NOT. phys%weak_boundary_state(tag)%active) CYCLE
            WRITE (tag_name, '(I0)') tag
            CALL save_prescribed_state(boundary_group_id, TRIM(tag_name), phys%weak_boundary_state(tag))
         END DO
         CALL HDF5_group_close(boundary_group_id, ierr)
      ENDIF
      CALL HDF5_string_array1D_saving(group_id2, phys%phyVarNam, 'physical_variable_names')
      CALL HDF5_string_array1D_saving(group_id2, phys%conVarNam, 'conservative_variable_names')
      CALL HDF5_real_saving(group_id2, phys%a, 'a')
      CALL HDF5_real_saving(group_id2, phys%Mref, 'Mref')
      CALL HDF5_real_saving(group_id2, phys%c1, 'c1')
      CALL HDF5_real_saving(group_id2, phys%c2, 'c2')
      CALL HDF5_real_saving(group_id2, phys%diff_pari, 'diff_pari')
      CALL HDF5_real_saving(group_id2, phys%diff_pare, 'diff_pare')
      CALL HDF5_real_saving(group_id2, phys%etapar, 'eta_parallel')
      CALL HDF5_real_saving(group_id2, phys%diff_n, 'diff_n')
      CALL HDF5_real_saving(group_id2, phys%diff_u, 'diff_u')
      CALL HDF5_real_saving(group_id2, phys%diff_e, 'diff_e')
      CALL HDF5_real_saving(group_id2, phys%diff_ee, 'diff_ee')
      CALL HDF5_real_saving(group_id2, phys%diff_vort, 'diff_vort')
      CALL HDF5_real_saving(group_id2, phys%diff_pot, 'diff_pot')
      CALL HDF5_real_saving(group_id2, phys%diff_nn, 'diff_nn')
      CALL HDF5_real_saving(group_id2, phys%diff_nn_min, 'diff_nn_min')
      CALL HDF5_real_saving(group_id2, phys%neutralp_ti_supp, 'neutralp_ti_supp')
      CALL HDF5_real_saving(group_id2, phys%ionization_ion_energy_fraction, &
           &'ionization_ion_energy_fraction')
      ! Gaussian power and geometry use the saved simulation reference scales.
      CALL HDF5_real_saving(group_id2, phys%heating_power, 'heating_power')
      CALL HDF5_real_saving(group_id2, phys%heating_dr, 'heating_dr')
      CALL HDF5_real_saving(group_id2, phys%heating_dz, 'heating_dz')
      CALL HDF5_real_saving(group_id2, phys%heating_sigmar, 'heating_sigmar')
      CALL HDF5_real_saving(group_id2, phys%heating_sigmaz, 'heating_sigmaz')
      CALL HDF5_real_saving(group_id2, phys%heating_ion_fraction, 'heating_ion_fraction')
      CALL HDF5_integer_saving(group_id2, phys%heating_equation, 'heating_equation')
      IF (ALLOCATED(input%gaussian_sources)) CALL save_gaussian_sources(group_id2, input%gaussian_sources)
      CALL HDF5_string_saving(group_id2, phys%neutral_flux_limiter_mode, 'neutral_flux_limiter_mode')
      CALL HDF5_string_saving(group_id2, phys%neutral_flux_limiter_tn_source, 'neutral_flux_limiter_tn_source')
      CALL HDF5_real_saving(group_id2, phys%neutral_flux_limiter_tn, 'neutral_flux_limiter_tn')
      CALL HDF5_real_saving(group_id2, phys%neutral_flux_limiter_eps, 'neutral_flux_limiter_eps')
      CALL HDF5_real_saving(group_id2, phys%neutral_flux_limiter_fs_fraction, 'neutral_flux_limiter_fs_fraction')
      CALL HDF5_real_saving(group_id2, phys%neutral_flux_limiter_fs_flux_min, 'neutral_flux_limiter_fs_flux_min')
      CALL HDF5_real_saving(group_id2, phys%Re, 'recycling')
      CALL HDF5_integer_saving(group_id2, phys%n_impurities, 'n_impurities')
      IF (phys%n_impurities > 0) THEN
         CALL HDF5_string_array1D_saving(group_id2, phys%impurity_names, 'impurity_names')
         CALL HDF5_array1D_saving(group_id2, phys%impurity_concentrations, phys%n_impurities, &
              &'impurity_concentrations')
#ifdef TEMPERATURE
         IF (ALLOCATED(phys%alpha_cooling_factor_impurities)) THEN
            CALL get_impurity_cooling_limits(impurity_temperature_limits, impurity_log_rate_limits)
            CALL HDF5_array2D_saving(group_id2, phys%alpha_cooling_factor_impurities, &
                 &SIZE(phys%alpha_cooling_factor_impurities, 1), phys%n_impurities, &
                 &'impurity_cooling_coefficients_adim')
            CALL HDF5_array1D_saving(group_id2, impurity_temperature_limits, 2, &
                 &'impurity_cooling_temperature_limits_adim')
            CALL HDF5_array1D_saving(group_id2, impurity_log_rate_limits, 2, &
                 &'impurity_cooling_log_rate_limits_adim')
         ENDIF
#endif
      ENDIF
      CALL HDF5_logical_saving(group_id2, phys%apply_trim, 'apply_trim')
      CALL HDF5_logical_saving(group_id2, phys%recycle_plasma_diffusion, 'recycle_plasma_diffusion')
      CALL HDF5_logical_saving(group_id2, phys%bohm_momentum_always_include_diffusion, 'bohm_momentum_always_include_diffusion')
      CALL HDF5_real_saving(group_id2, phys%Zeff, 'Zeff')
      CALL HDF5_real_saving(group_id2, phys%Pohmic, 'ohmic_coeff')
      CALL HDF5_real_saving(group_id2, phys%Re_pump, 'recycling_pump')
      CALL HDF5_real_saving(group_id2, phys%Re_n, 'recycling_neutral')
      CALL HDF5_real_saving(group_id2, phys%Re_n_pump, 'recycling_neutral_pump')
      CALL HDF5_real_saving(group_id2, phys%puff, 'puff')
      CALL HDF5_real_saving(group_id2, phys%r_axis, 'r_axis')
      CALL HDF5_real_saving(group_id2, phys%z_axis, 'z_axis')
      CALL HDF5_real_saving(group_id2, phys%a_minor, 'a_minor')
      IF (switch%ME) THEN
         IF (switch%diff_reverse_Ip) THEN
            CALL HDF5_real_saving(group_id2, phys%I_0, 'I_0')
            CALL HDF5_real_saving(group_id2, phys%I_p, 'I_p')
            CALL HDF5_real_saving(group_id2, phys%ME_diff_n, 'ME_diff_n')
            CALL HDF5_real_saving(group_id2, phys%ME_diff_u, 'ME_diff_u')
            CALL HDF5_real_saving(group_id2, phys%ME_diff_e, 'ME_diff_e')
            CALL HDF5_real_saving(group_id2, phys%ME_diff_ee, 'ME_diff_ee')
         ENDIF
      END IF
      IF (switch%ME .OR. .NOT. time%legacy_input) CALL save_feedback_state(group_id2)
      if (switch%external_heating) THEN
#ifdef PARALL
         CALL HDF5_array1D_saving(group_id2, external_heating_ions_glob, SIZE(external_heating_ions_glob), 'external_heating_ions')
         CALL HDF5_array1D_saving(group_id2, external_heating_electrons_glob, SIZE(external_heating_electrons_glob), 'external_heating_electrons')
#else
         CALL HDF5_array1D_saving(group_id2, phys%external_heating_ions, SIZE(phys%external_heating_ions), 'external_heating_ions')
         CALL HDF5_array1D_saving(group_id2, phys%external_heating_electrons, SIZE(phys%external_heating_electrons), 'external_heating_electrons')
#endif
      ENDIF
      CALL HDF5_real_saving(group_id2, phys%tie, 'tau_ie')
      CALL HDF5_real_saving(group_id2, phys%dfcoef, 'dfcoef')
      CALL HDF5_real_saving(group_id2, phys%dexbcoef, 'dexbcoef')
      CALL HDF5_real_saving(group_id2, phys%bohmth, 'bohmth')
#ifndef TEMPERATURE
      CALL HDF5_real_saving(group_id2, phys%bohm_density_thresh, 'bohm_density_thresh')
#endif
      CALL HDF5_real_saving(group_id2, phys%bohm_energy_thresh, 'bohm_energy_thresh')
      CALL HDF5_real_saving(group_id2, phys%epn, 'epn')
      CALL HDF5_real_saving(group_id2, phys%Gmbohm, 'Gmbohm')
      CALL HDF5_real_saving(group_id2, phys%Gmbohme, 'Gmbohme')
      CALL HDF5_real_saving(group_id2, phys%Potfloat, 'Potfloat')
      CALL HDF5_array1d_saving_int(group_id2, phys%bcflags, 10, 'boundary_flags')
      IF (switch%flux_limiter) THEN
         CALL HDF5_real_saving(group_id2, phys%c_fli, 'c_fli')
         CALL HDF5_real_saving(group_id2, phys%c_fle, 'c_fle')
      ENDIF
      CALL HDF5_string_saving(group_id2, phys%core_heat_conduction_mode, 'core_heat_conduction_mode')
      CALL HDF5_real_saving(group_id2, phys%T_fluxlim_maxi, 'T_fluxlim_maxi')
      CALL HDF5_real_saving(group_id2, phys%T_fluxlim_maxe, 'T_fluxlim_maxe')
      IF (switch%import_diffusion_1D) THEN 
         CALL HDF5_array1D_saving(group_id2, legacy_diffusion%rho_grid, legacy_diffusion%nrho, 'rho_1D')
         CALL HDF5_array1D_saving(group_id2, legacy_diffusion%d_fs, legacy_diffusion%nrho, 'diff_n_1D')
         CALL HDF5_array1D_saving(group_id2, legacy_diffusion%nu_mom_fs, legacy_diffusion%nrho, 'diff_u_1D')
         CALL HDF5_array1D_saving(group_id2, legacy_diffusion%chi_i_fs, legacy_diffusion%nrho, 'diff_e_1D')
         CALL HDF5_array1D_saving(group_id2, legacy_diffusion%chi_e_fs, legacy_diffusion%nrho, 'diff_ee_1D')
      ENDIF
      CALL HDF5_group_close(group_id2, ierr)
         

      ! Record the convergence/recovery policy; restart inputs select the new run's policy.
      CALL HDF5_group_create('adaptivity', group_id1, group_id2, ierr)
      CALL HDF5_logical_saving(group_id2, numer%check_neutral_positivity, 'check_neutral_positivity')
      CALL HDF5_logical_saving(group_id2, adapt%align_mesh, 'align_mesh')
      CALL HDF5_real_saving(group_id2, adapt%alignment_max_stretch, 'alignment_max_stretch')
      CALL HDF5_integer_saving(group_id2, adapt%evaluator, 'evaluator')
      CALL HDF5_integer_saving(group_id2, adapt%max_boundary_repairs, 'max_boundary_repairs')
      CALL HDF5_real_saving(group_id2, adapt%mesh_size_min, 'mesh_size_min')
      CALL HDF5_real_saving(group_id2, adapt%mesh_size_max, 'mesh_size_max')
      CALL HDF5_real_saving(group_id2, adapt%gradient_spacing_ratio, 'gradient_spacing_ratio')
      IF (ALLOCATED(adapt%gradient_fields)) CALL HDF5_array1D_saving_int(group_id2,adapt%gradient_fields, &
           SIZE(adapt%gradient_fields),'gradient_fields')
      CALL HDF5_logical_saving(group_id2, adapt%velocity_local_sound, 'velocity_local_sound')
      CALL HDF5_logical_saving(group_id2, adapt%limit_transfer, 'limit_transfer')
      CALL HDF5_logical_saving(group_id2, adapt%repair_initial_mesh, 'repair_initial_mesh')
      CALL HDF5_real_saving(group_id2, adapt%projection_recovery_distance_ratio, &
           'projection_recovery_distance_ratio')
      CALL HDF5_group_close(group_id2, ierr)

      ! Create switches parameters group
      CALL HDF5_group_create('switches', group_id1, group_id2, ierr)
      CALL HDF5_logical_saving(group_id2, switch%driftdia, 'diamagnetic_drift')
      CALL HDF5_logical_saving(group_id2, switch%driftexb, 'ExB_drift')
      CALL HDF5_logical_saving(group_id2, switch%steady, 'steady')
      IF (switch%dd_metis .AND. MPIvar%glob_size > 1) &
           CALL HDF5_logical_saving(group_id2, switch%dd_metis, 'dd_metis')
      CALL HDF5_integer_saving(group_id2, switch%testcase, 'testcase')
      CALL HDF5_logical_saving(group_id2, switch%ohmicsrc, 'ohmicsrc')
      CALL HDF5_logical_saving(group_id2, switch%ME, 'ME')
      CALL HDF5_integer_saving(group_id2, switch%target_variable, 'target_variable')
      CALL HDF5_logical_saving(group_id2, switch%rmp, 'RMP')
      CALL HDF5_logical_saving(group_id2, switch%ripple, 'Ripple')
      CALL HDF5_logical_saving(group_id2, switch%psdtime, 'psdtime')
      CALL HDF5_real_saving(group_id2, switch%diffred, 'diffred')
      CALL HDF5_integer_saving(group_id2, switch%shockcp, 'shockcp')
      CALL HDF5_integer_saving(group_id2, switch%difcor, 'difcor')
      CALL HDF5_integer_saving(group_id2, switch%thresh, 'thresh')
      CALL HDF5_logical_saving(group_id2, switch%filter, 'filter')
      CALL HDF5_logical_saving(group_id2, switch%ckeramp, 'ckeramp')
      CALL HDF5_logical_saving(group_id2, switch%saveNR, 'saveNR')
      IF (switch%saveNR_debug) CALL HDF5_logical_saving(group_id2, switch%saveNR_debug, 'saveNR_debug')
      CALL HDF5_logical_saving(group_id2, switch%fixdPotLim, 'fixdPotLim')
      CALL HDF5_logical_saving(group_id2, switch%dirivortcore, 'dirivortcore')
      CALL HDF5_logical_saving(group_id2, switch%dirivortlim, 'dirivortlim')
      CALL HDF5_logical_saving(group_id2, switch%convvort, 'convvort')
      CALL HDF5_logical_saving(group_id2, switch%logrho, 'logrho')
      CALL HDF5_logical_saving(group_id2, switch%flux_limiter, 'flux_limiter')
      CALL HDF5_logical_saving(group_id2, switch%impurity_radiation, 'impurity_radiation')
      CALL HDF5_logical_saving(group_id2, switch%external_heating, 'external_heating')
      CALL HDF5_logical_saving(group_id2, switch%import_diffusion_1D, 'import_diffusion_1D')
      CALL HDF5_logical_saving(group_id2, switch%neutral_perpendicular_diffusion, 'neutral_perpendicular_diffusion')
      CALL HDF5_logical_saving(group_id2, switch%neutral_wall_sources_in_elements, 'neutral_wall_sources_in_elements')
      CALL HDF5_logical_saving(group_id2, switch%neutral_flux_limiter_save_diagnostics, &
           &'neutral_flux_limiter_save_diagnostics')
#ifndef TOR3D
      CALL HDF5_logical_saving(group_id2, switch%neutral_flux_limiter_save_diagnostics, 'neutral_flux_limiter_save_2d')
#endif
      CALL HDF5_string_saving(group_id2, &
           balance_diagnostics_mode_name(balance_diag%get_mode()), &
           'balance_diagnostics_mode')
      CALL HDF5_group_close(group_id2, ierr)

      ! Create numerics parameters group
      CALL HDF5_group_create('numerics', group_id1, group_id2, ierr)
      CALL HDF5_integer_saving(group_id2, numer%nrp, 'Max_number_of_NR_iterations')
      CALL HDF5_real_saving(group_id2, numer%tnr, 'NR_convergence_criterium')
      CALL HDF5_string_saving(group_id2, TRIM(numer%newton_formulation), 'newton_formulation')
      CALL HDF5_string_saving(group_id2, TRIM(numer%newton_convergence), 'newton_convergence')
      CALL HDF5_real_saving(group_id2, numer%residual_atol, 'residual_atol')
      CALL HDF5_real_saving(group_id2, numer%residual_rtol, 'residual_rtol')
      CALL HDF5_array1d_saving(group_id2, numer%residual_scales, SIZE(numer%residual_scales), 'residual_scales')
      CALL HDF5_real_saving(group_id2, numer%ttm, 'Time_convergence_criterium')
      CALL HDF5_real_saving(group_id2, numer%div, 'Divergence_criterium')
      CALL HDF5_array1d_saving(group_id2, numer%tau, SIZE(numer%tau), 'Stabilization_parameter')
      CALL HDF5_real_saving(group_id2, numer%sc_coe, 'Shock_capturing_parameter')
      CALL HDF5_real_saving(group_id2, numer%sc_sen, 'Shock_capturing_sensibility')
      CALL HDF5_real_saving(group_id2, numer%dc_coe, 'Diffusion_coefficient_in_corners')
      CALL HDF5_real_saving(group_id2, numer%thr, 'Threshold_to_limit_rho')
      CALL HDF5_real_saving(group_id2, numer%thrpre, 'Threshold_to_limit_pressure')
      CALL HDF5_integer_saving(group_id2, numer%stab, 'Stabilization_type')
      IF (numer%newton_positivity_backtracking) THEN
         CALL HDF5_logical_saving(group_id2,.TRUE.,'newton_positivity_backtracking')
         CALL HDF5_real_saving(group_id2,numer%newton_backtrack_min,'newton_backtrack_min')
      ENDIF
      CALL HDF5_real_saving(group_id2, numer%dumpnr, 'dumping_factor_for_Newton_Raphson')
      CALL HDF5_integer_saving(group_id2, numer%ntor, 'Number_of_elements_in_the_toroidal_direction')
      CALL HDF5_integer_saving(group_id2, numer%ptor, 'Polynomial_degree_in_the_toroidal_direction')
      CALL HDF5_real_saving(group_id2, numer%tmax, 'Max_extention_in_the_toroidal_direction')
      CALL HDF5_integer_saving(group_id2, numer%npartor, 'Number_of_MPI_divisions_in_the_toroidal_direction')
      CALL HDF5_real_saving(group_id2, numer%exbdump, 'Dumping_for_ExB_drift')
      CALL HDF5_real_saving(group_id2, numer%neutralp_lambda, 'NeutralP_lambda')
      CALL HDF5_group_close(group_id2, ierr)

      ! Create time parameters group
      CALL HDF5_group_create('time', group_id1, group_id2, ierr)
      CALL HDF5_real_saving(group_id2, time%dt0, 'Initial_time_step')
      CALL HDF5_real_saving(group_id2, time%dt, 'Current_time_step')
      CALL HDF5_real_saving(group_id2, time%t_final, 'Final_time')
      CALL HDF5_integer_saving(group_id2, time%it, 'Current_time_step_number')
      CALL HDF5_integer_saving(group_id2, time%ik, 'Current_pseudo_time_step_number')
      CALL HDF5_integer_saving(group_id2, time%nts, 'Number_of_time_steps')
      CALL HDF5_integer_saving(group_id2, time%tis, 'Time_integration_scheme')
      CALL HDF5_real_saving(group_id2, time%t, 'Current_time')
      CALL HDF5_logical_saving(group_id2, .NOT. switch%steady .AND. .NOT. switch%psdtime, 'Physical_time_evolution')
      CALL HDF5_real_saving(group_id2, time%t*simpar%refval_time, 'Current_time_seconds')
      IF (.NOT.time%legacy_input .OR. time%mode == 'adaptive') &
           CALL HDF5_string_saving(group_id2, time%mode, 'Time_mode')
      IF (.NOT. time%legacy_input) THEN
         CALL save_equilibrium_position(group_id2)
         CALL save_time_step_state(group_id2)
      ENDIF
      CALL HDF5_group_close(group_id2, ierr)

      ! Create geometry parameters group
      CALL HDF5_group_create('geometry', group_id1, group_id2, ierr)
      CALL HDF5_real_saving(group_id2, geom%R0, 'Major_radius')
      CALL HDF5_real_saving(group_id2, geom%q, 'Safety_factor')
      CALL HDF5_group_close(group_id2, ierr)

      ! Create time parameters group
      CALL HDF5_group_create('magnetic', group_id1, group_id2, ierr)
      CALL HDF5_real_saving(group_id2, magn%amp_rmp, 'Amplitude_RMP')
      CALL HDF5_integer_saving(group_id2, magn%nbCoils_rmp, 'Number_coils_RMP')
      CALL HDF5_integer_saving(group_id2, magn%parite, 'Parity_RMP')
      CALL HDF5_integer_saving(group_id2, magn%nbRow, 'number_rows_RMP')
      CALL HDF5_real_saving(group_id2, magn%amp_ripple, 'Amplitude_Ripple')
      CALL HDF5_integer_saving(group_id2, magn%nbCoils_ripple, 'Number_coils_Ripple')
      CALL HDF5_real_saving(group_id2, magn%triang, 'Triangularity')
      CALL HDF5_real_saving(group_id2, magn%ellip, 'Ellipticity')
      CALL HDF5_group_close(group_id2, ierr)

      CALL HDF5_group_close(group_id1, ierr)


    ENDSUBROUTINE save_simulation_parameters

#if defined(NEUTRAL) && defined(TEMPERATURE) && defined(AMJUELSPLINES) && defined(EXPANDEDCX) && (defined(THERMALCX) || defined(AMJUELCX))
    SUBROUTINE save_hydrogen_rates(parent_id)
      INTEGER(HID_T), INTENT(IN) :: parent_id
      INTEGER(HID_T) :: rates_id
      INTEGER :: ierr_local

      CALL HDF5_group_create('hydrogen_rates', parent_id, rates_id, ierr_local)
      CALL HDF5_integer_saving(rates_id, 1, 'schema_version')
      CALL HDF5_string_saving(rates_id, 'AMJUEL 2.1.5JH', 'ionization_model')
#ifdef THREEBODYREC
      CALL HDF5_string_saving(rates_id, 'AMJUEL 2.1.8JH', 'recombination_model')
#else
      CALL HDF5_string_saving(rates_id, 'AMJUEL 2.1.8a', 'recombination_model')
#endif
#ifdef THERMALCX
      CALL HDF5_string_saving(rates_id, 'OpenADAS thermal', 'charge_exchange_model')
#else
      CALL HDF5_string_saving(rates_id, 'AMJUEL 3.1.8 FJ', 'charge_exchange_model')
#endif
      CALL HDF5_array2D_saving(rates_id, phys%alpha_iz, 9, 9, 'ionization_coefficients_adim')
      CALL HDF5_array2D_saving(rates_id, phys%alpha_rec, 9, 9, 'recombination_coefficients_adim')
      CALL HDF5_array2D_saving(rates_id, phys%alpha_energy_iz, 9, 9, 'ionization_energy_coefficients_adim')
      CALL HDF5_array2D_saving(rates_id, phys%alpha_energy_rec, 9, 9, 'recombination_energy_coefficients_adim')
      CALL HDF5_array1D_saving(rates_id, phys%alpha_cx, SIZE(phys%alpha_cx), 'charge_exchange_coefficients_adim')
      CALL HDF5_array1D_saving(rates_id, [neutral_rt%eirene_te_min, neutral_rt%eirene_te_max], 2, &
           &'electron_temperature_limits_adim')
      CALL HDF5_array1D_saving(rates_id, [neutral_rt%eirene_ti_min, neutral_rt%eirene_ti_max], 2, &
           &'ion_temperature_limits_adim')
      CALL HDF5_array1D_saving(rates_id, [neutral_rt%eirene_ne_min, neutral_rt%eirene_ne_max], 2, 'density_limits_adim')
      CALL HDF5_real_saving(rates_id, neutral_rt%te_floor, 'electron_temperature_fallback_adim')
      CALL HDF5_real_saving(rates_id, neutral_rt%ti_floor, 'ion_temperature_floor_adim')
      CALL HDF5_real_saving(rates_id, neutral_ne_floor, 'density_fallback_adim')
      CALL HDF5_real_saving(rates_id, neutral_rt%state_tol, 'state_tolerance_adim')
      CALL HDF5_real_saving(rates_id, neutral_rydberg_energy_phys, 'recombination_energy_ev')
      CALL HDF5_group_close(rates_id, ierr_local)
    END SUBROUTINE save_hydrogen_rates
#endif

    SUBROUTINE save_prescribed_state(parent_id, name, state, flux_gaussian_width)
      INTEGER(HID_T), INTENT(IN) :: parent_id
      CHARACTER(LEN=*), INTENT(IN) :: name
      TYPE(Prescribed_state), INTENT(IN) :: state
      REAL*8, OPTIONAL, INTENT(IN) :: flux_gaussian_width
      INTEGER(HID_T) :: state_group_id

      CALL HDF5_group_create(name, parent_id, state_group_id, ierr)
      CALL HDF5_real_saving(state_group_id, state%density*simpar%refval_density, 'density_m3')
      CALL HDF5_real_saving(state_group_id, state%parallel_velocity*simpar%refval_speed, 'parallel_velocity_ms')
#ifdef TEMPERATURE
      CALL HDF5_real_saving(state_group_id, state%ion_temperature*simpar%refval_temperature, 'ion_temperature_ev')
      CALL HDF5_real_saving(state_group_id, state%electron_temperature*simpar%refval_temperature, 'electron_temperature_ev')
#endif
      IF (phys%idx_rhon_eq > 0) &
           CALL HDF5_real_saving(state_group_id, state%neutral_density*simpar%refval_neutral, 'neutral_density_m3')
      IF (phys%idx_gamman_eq > 0) &
           CALL HDF5_real_saving(state_group_id, state%neutral_parallel_flux*simpar%refval_neutral*simpar%refval_speed, &
                'neutral_parallel_flux_m2s')
#ifdef KEQUATION
      IF (phys%idx_k_eq > 0) CALL HDF5_real_saving(state_group_id, state%k*simpar%refval_k, 'k_m2s2')
#endif
      IF (PRESENT(flux_gaussian_width)) &
           CALL HDF5_real_saving(state_group_id, flux_gaussian_width, 'flux_gaussian_width')
      CALL HDF5_group_close(state_group_id, ierr)
    END SUBROUTINE save_prescribed_state


  ENDSUBROUTINE HDF5_save_solution

  SUBROUTINE create_solution_file(filename, file_id, ierr, keep_existing)
    CHARACTER(:), ALLOCATABLE, INTENT(INOUT) :: filename
    INTEGER(HID_T), INTENT(OUT) :: file_id
    INTEGER, INTENT(OUT) :: ierr
    LOGICAL, OPTIONAL, INTENT(IN) :: keep_existing
    CHARACTER(:), ALLOCATABLE :: stem
    CHARACTER(20) :: suffix
    INTEGER :: repeat
    LOGICAL :: exclusive, exists

    exclusive = .FALSE.
    IF (PRESENT(keep_existing)) exclusive = keep_existing
    IF (.NOT. exclusive) THEN
       CALL HDF5_create(filename, file_id, ierr)
       RETURN
    ENDIF

    ! A timestep retry or predictor fallback can repeat the same step, mesh and NR.
    stem = filename(:LEN(filename)-3) ! strip .h5
    CALL H5open_f(ierr)
    DO repeat = 0, HUGE(repeat)-1
       IF (repeat > 0) THEN
          WRITE(suffix,'(A,I0.4)') '_repeat', repeat
          filename = stem//TRIM(suffix)//'.h5'
       ENDIF
       INQUIRE(FILE=filename, EXIST=exists)
       IF (exists) CYCLE
       CALL H5Fcreate_f(filename, H5F_ACC_EXCL_F, file_id, ierr)
       IF (ierr == 0) RETURN
       INQUIRE(FILE=filename, EXIST=exists)
       IF (.NOT. exists) EXIT
    ENDDO
    WRITE(*,'(2A)') 'Could not create NR debug snapshot ', filename
    ERROR STOP 1
  END SUBROUTINE create_solution_file

  SUBROUTINE HDF5_load_mesh_from_solution(fname)
    !*************************************
    !              2D case
    !*************************************


    CHARACTER(LEN=*) :: fname
    CHARACTER(len=1000) :: fname_complete
    CHARACTER(10)  :: str
    REAL*8, PARAMETER::tol = 1e-6
    REAL*8 :: xmin
    INTEGER :: elemType, ndim, Nnodes, Nelems, Nnodesperelem
    INTEGER :: Nextfaces, Nnodesperface, Nfaces, IERR
    INTEGER(HID_T) :: file_id, group_id
#ifdef TOR3D
    INTEGER         :: i
#ifdef PARALL
    CHARACTER(70)   :: nid, npr
    LOGICAL         :: has_mesh_file
#endif
#endif


    CALL resolve_input_filename(fname, '.h5', fname_complete, ierr)
#if defined(TOR3D) && defined(PARALL)
    IF (ierr /= 0 .AND. MPIvar%npol .GT. 1) THEN
       WRITE (nid, *) MPIvar%ipol
       WRITE (npr, *) MPIvar%npol
       fname_complete = TRIM(ADJUSTL(fname))//'_'//TRIM(ADJUSTL(nid))//'_'//TRIM(ADJUSTL(npr))//'.h5'
       INQUIRE (FILE=TRIM(fname_complete), EXIST=has_mesh_file)
       IF (has_mesh_file) ierr = 0
    END IF
#endif
    IF (ierr /= 0) THEN
       IF (MPIvar%glob_id == 0) WRITE(6,*) 'Restart mesh input file not found: ', TRIM(fname_complete)
       STOP 1
    ENDIF
    IF (utils%printint > 0) THEN
       PRINT *, 'Loading mesh.'
       PRINT *, '        '
    ENDIF

    CALL HDF5_open(fname_complete, file_id, IERR)
    IF (IERR .NE. 0) THEN
       WRITE (6, *) "Error opening mesh from solution file: ", fname_complete
       STOP
    ENDIF

    CALL HDF5_group_open(file_id, 'mesh', group_id, ierr)
    IF (IERR .NE. 0) THEN
       WRITE (6, *) "Error opening group 'mesh'"
       STOP
    ENDIF
    CALL HDF5_integer_reading(group_id, elemType, 'elemType', ierr)
    IF (IERR .NE. 0) THEN
       WRITE (6, *) "Error reading integer: elemType"
       STOP
    ENDIF
    CALL HDF5_integer_reading(group_id, ndim, 'Ndim', ierr)
    IF (IERR .NE. 0) THEN
       WRITE (6, *) "Error reading integer: Ndim"
       STOP
    ENDIF
    CALL HDF5_integer_reading(group_id, Nnodes, 'Nnodes', ierr)
    IF (IERR .NE. 0) THEN
       WRITE (6, *) "Error reading integer: Nnodes"
       STOP
    ENDIF
    CALL HDF5_integer_reading(group_id, Nelems, 'Nelems', ierr)
    IF (IERR .NE. 0) THEN
       WRITE (6, *) "Error reading integer: Nelems"
       STOP
    ENDIF
    CALL HDF5_integer_reading(group_id, Nnodesperelem, 'Nnodesperelem', ierr)
    IF (IERR .NE. 0) THEN
       WRITE (6, *) "Error reading integer: Nnodesperelem"
       STOP
    ENDIF
    CALL HDF5_integer_reading(group_id, Nnodesperface, 'Nnodesperface', ierr)
    IF (IERR .NE. 0) THEN
       WRITE (6, *) "Error reading integer: Nnodesperface"
       STOP
    ENDIF
    CALL HDF5_integer_reading(group_id, Nextfaces, 'Nextfaces', ierr)
    IF (IERR .NE. 0) THEN
       WRITE (6, *) "Error reading integer: Nextfaces"
       STOP
    ENDIF
    CALL HDF5_integer_reading(group_id, Nfaces, 'Nfaces', ierr)
    IF (IERR .NE. 0) THEN
       WRITE (6, *) "Error reading integer: Nfaces"
       STOP
    ENDIF

    ALLOCATE (Mesh%T(Nelems, Nnodesperelem))
    ALLOCATE (Mesh%X(Nnodes, ndim))

    ALLOCATE (Mesh%Tb(Nextfaces, Nnodesperface))
    ALLOCATE (Mesh%boundaryFlag(Nextfaces))

    CALL HDF5_array2D_reading_int(group_id, Mesh%T, 'T', ierr)
    IF (IERR .NE. 0) THEN
       WRITE (6, *) "Error reading mesh connectivity T"
       STOP
    ENDIF
    CALL HDF5_array2D_reading_int(group_id, Mesh%Tb, 'Tb', ierr)
    IF (IERR .NE. 0) THEN
       WRITE (6, *) "Error reading boundary connectivity Tb"
       STOP
    ENDIF
    CALL HDF5_array1D_reading_int(group_id, Mesh%boundaryFlag, 'boundaryFlag', ierr)
    IF (IERR .NE. 0) THEN
       WRITE (6, *) "Error reading boundaryFlag"
       STOP
    ENDIF
    CALL HDF5_array2D_reading(group_id, Mesh%X, 'X', ierr)
    IF (IERR .NE. 0) THEN
       WRITE (6, *) "Error reading coordinate matrix X"
       STOP
    ENDIF

    CALL HDF5_group_close(group_id, ierr)

    CALL HDF5_close(file_id)

    !************************************************************************
    !   CONFIRMATION MESSAGE FOR THE USER
    !************************************************************************
    IF(MPIvar%glob_id .EQ. 0) THEN
      WRITE (6, *) "Mesh read from solution file: ", TRIM(ADJUSTL(fname_complete))
    ENDIF

    Mesh%Ndim = ndim
    Mesh%Nnodes = Nnodes
    Mesh%Nelems = Nelems
    Mesh%Nnodesperelem = Nnodesperelem
    Mesh%Nnodesperface = Nnodesperface
    Mesh%elemType = elemType
    Mesh%Nextfaces = Nextfaces

    xmin = MINVAL(Mesh%X(:,1))
    ! Apply shift if axisymmetric case
    IF ((switch%axisym .AND. switch%testcase .GE. 60 .AND. switch%testcase .LT. 80) .OR. (switch%axisym .AND. xmin < tol)) THEN
       IF (MPIvar%glob_id .EQ. 0) THEN
          WRITE (6, *) "*** Applying translation in axisymmetric case!"
       ENDIF
       Mesh%X(:, 1) = Mesh%X(:, 1) + geom%R0
    END IF

    ! Apply length scale
    Mesh%X = Mesh%X/phys%lscale
    Mesh%xmax = MAXVAL(Mesh%X(:, 1))
    Mesh%xmin = MINVAL(Mesh%X(:, 1))
    Mesh%ymax = MAXVAL(Mesh%X(:, 2))
    Mesh%ymin = MINVAL(Mesh%X(:, 2))


    IF (utils%printint > 0) THEN
       IF (MPIvar%glob_id .EQ. 0) THEN
          IF (elemType == 0) THEN
             WRITE (str, '(A)') 'triangles'
          ELSEIF (elemType == 1) THEN
             WRITE (str, '(A)') 'quads'
          ELSEIF (elemType == 2) THEN
             WRITE (str, '(A)') 'thetra'
          ELSEIF (elemType == 3) THEN
             WRITE (str, '(A)') 'hexa'
          END IF
          WRITE (6, *) '*************************************************'
          WRITE (6, *) '*                    MESH                       *'
          WRITE (6, *) '*************************************************'
          WRITE (6, '(A,I18)') ' Number of dimensions:         ', ndim
          WRITE (6, '(A,A34)') ' Element type: ', TRIM(str)
          WRITE (6, '(A,I18)') ' Number of elements:           ', Nelems
          WRITE (6, '(A,I18)') ' Number of nodes:              ', Nnodes
          WRITE (6, '(A,I18)') ' Number of nodes per element:  ', Nnodesperelem
          WRITE (6, '(A,I18)') ' Number of nodes per face:     ', Nnodesperface
          WRITE (6, '(A,I18)') ' Number of exterior faces:     ', Nextfaces
          WRITE (6, *) ' '
          WRITE (6, *) ' '
          IF (utils%printint > 1) THEN
             WRITE (6, *) "Connectivity matrix T:"
             CALL displayMatrixInt(Mesh%T)
             WRITE (6, *) "Boundary connectivity matrix Tb:"
             CALL displayMatrixInt(Mesh%Tb)
          END IF
       ENDIF
    ENDIF

  endsubroutine HDF5_load_mesh_from_solution

  !**********************************************************************
  ! Load solution in HDF5 file format
  !**********************************************************************
  SUBROUTINE HDF5_load_solution(fname)

    USE LinearAlgebra, ONLY: tensorsumint, colint,col
    IMPLICIT NONE

    CHARACTER(LEN=1000) :: fname
    CHARACTER(len=100), POINTER :: mod_ptr
    CHARACTER(len=100), TARGET :: model_string

    INTEGER :: ierr
    CHARACTER(len=1000) :: fname_complete
    INTEGER(HID_T) :: file_id, group_id
#if !defined(TOR3D) || !defined(TEMPERATURE)
    INTEGER(HID_T) ::group_id2
#endif

#ifdef TOR3D
    CHARACTER(70)  :: nip, nit, ngd, nid, npr
    CHARACTER(5)   :: restart_kind
    CHARACTER(LEN(fname)) :: restart_stem
    INTEGER :: stem_length
    INTEGER :: ntorloc, iel, ifa, iface, Fi, itor, dd, iel3, i, j, N2d, Nfl, Np1d, Np2d
    INTEGER, ALLOCATABLE :: ind_q_add(:), indu2D(:), indq2D(:), indu3D(:), indq3D(:), indufp(:), induf2D(:), induf3D(:), indul(:), indql(:), indutl(:)
    REAL*8, ALLOCATABLE    :: u2D(:), q2D(:), ut2D(:), q2D_add(:, :)
    REAL, POINTER:: u_aux(:), u_tilde_aux(:), q_aux(:)
#endif
    INTEGER :: Neq, Ndim, Nel, Np, Nfg, Nf, sizeutilde, sizeu, it
    REAL*8, ALLOCATABLE       :: uaux(:,:),utaux(:,:),qaux(:,:)
    INTEGER              :: logrho_ptr = 0
    Neq = phys%Neq
    mod_ptr => model_string
#ifdef TOR3D
    restart_kind = ADJUSTL(fname(SCAN(fname, '/', BACK=.TRUE.)+1:))
    IF (restart_kind /= 'Sol3D' .AND. restart_kind /= 'Sol2D') THEN
       IF (MPIvar%glob_id == 0) WRITE (6,*) 'Toroidal restart filename must start with Sol3D or Sol2D: ', TRIM(fname)
       ERROR STOP 1
    ENDIF
    restart_stem = ADJUSTL(fname)
    stem_length = LEN_TRIM(restart_stem)
    IF (restart_stem(stem_length-2:stem_length) == '.h5') restart_stem(stem_length-2:) = ''
#ifdef PARALL
    IF (MPIvar%ntor .GT. 1) THEN
       ntorloc = numer%ntor/MPIvar%ntor + 1
    ELSE
       ntorloc = numer%ntor
    ENDIF
#else
    ntorloc = numer%ntor
#endif
    Ndim = 3                             ! N. of dimensions
    N2d = Mesh%Nelems                   ! N. of 2D elements
    Nel = N2d*ntorloc                      ! N. of 3D elements
    Np1d = refElTor%Nnodes1D             ! N. of nodes for each toroidal 1d element
    Np2d = refElPol%Nnodes2D             ! N. of nodes for each poloidal 2D element
    Np = Np2d*Np1d                     ! N. of nodes for each 3D element
    Nfl = refElPol%Nnodes1D*Np1d        ! N. of nodes in the lateral faces
    Nfg = Np2d*2 + refElPol%Nfaces*Nfl    ! N. of nodes in all the faces of a 3D element
    Nf = Mesh%Nfaces                   ! N. of faces in the 2D mesh
    sizeu = Neq*Nel*Np                    ! Size of u
#ifdef PARALL
    IF (MPIvar%ntor .GT. 1) THEN
       sizeutilde = Neq*ntorloc*(Nfl*Nf + Np2d*N2d) + Neq*Np2d*N2d! Size of utilde
    ELSE
       sizeutilde = Neq*ntorloc*(Nfl*Nf + Np2d*N2d)! Size of utilde
    ENDIF
#else
    sizeutilde = Neq*ntorloc*(Nfl*Nf + Np2d*N2d)! Size of utilde
#endif
#else
    Ndim = 2
    Nel = Mesh%Nelems
    Np = refElPol%Nnodes2D
    Nf = refElPol%Nfaces
    Nfg = refElPol%Nfacenodes*Nf
    sizeu = Neq*Nel*Np
    sizeutilde = Neq*Mesh%Nfaces*Mesh%Nnodesperface
#endif

    ALLOCATE (sol%u(sizeu))
    ALLOCATE (sol%u_tilde(sizeutilde))
    ALLOCATE (sol%q(sizeu*Ndim))

#ifdef TOR3D
    !*************************************
    !              3D case
    !*************************************

    IF (restart_kind == 'Sol3D') THEN
       ! Initialization with a 3D solution
       WRITE (6, *) "3D initial solution"

       CALL resolve_input_filename(fname, '.h5', fname_complete, ierr)
       IF (ierr /= 0 .AND. MPIvar%glob_size .GT. 1) THEN
          WRITE (nip, *) MPIvar%ipol
          WRITE (nit, *) MPIvar%itor
          WRITE (ngd, *) MPIvar%glob_size
          fname_complete = TRIM(restart_stem)//'_ip'//TRIM(ADJUSTL(nip))//'_it'//TRIM(ADJUSTL(nit))//'_np'//TRIM(ADJUSTL(ngd))//'.h5'
       END IF

       CALL HDF5_open(fname_complete, file_id, IERR)
       IF (IERR /= 0) THEN
          IF (MPIvar%glob_id == 0) WRITE(6,*) '3D restart solution not found: ', TRIM(fname_complete)
          ERROR STOP 1
       END IF
       CALL HDF5_group_open(file_id, 'simulation_parameters', group_id, ierr)
       CALL HDF5_string_reading(group_id, mod_ptr, 'model')
#ifndef TEMPERATURE
       CALL HDF5_group_open(group_id, 'switches', group_id2, ierr)
       CALL HDF5_integer_reading(group_id2, logrho_ptr, 'logrho')
       CALL HDF5_group_close(group_id2, ierr)
#else
       IF(switch%logrho) THEN
          logrho_ptr = 1
       ELSE
          logrho_ptr = 0
       ENDIF
#endif
       ! Check if the readed solution corresponds to the right model
       IF (simpar%model .NE. model_string) THEN
          WRITE (6, *) "Wrong model in loaded solution | Loaded model: ", model_string, " | Current model: ", simpar%model
          STOP
       ENDIF

       CALL check_restart_mesh(.TRUE.)
       CALL restore_restart_time(group_id)
       CALL HDF5_group_close(group_id, ierr)
       CALL load_restart_arrays(sol%u, sol%q, sol%u_tilde)
       IF (time%legacy_input .AND. .NOT. switch%ME) CALL HDF5_integer_reading(file_id, time%it, 'it')
       CALL HDF5_close(file_id)
    ELSE
       ! Initialization with a 2D solution
       WRITE (6, *) "2D initial solution: propagating in the torus..."

       CALL resolve_input_filename(fname, '.h5', fname_complete, ierr)
       IF (ierr /= 0 .AND. MPIvar%glob_size .GT. 1) THEN
          WRITE (nid, *) MPIvar%ipol
          WRITE (npr, *) MPIvar%npol
          fname_complete = TRIM(restart_stem)//'_'//TRIM(ADJUSTL(nid))//'_'//TRIM(ADJUSTL(npr))//'.h5'
       END IF

       CALL HDF5_open(fname_complete, file_id, IERR)
       IF (IERR /= 0) THEN
          IF (MPIvar%glob_id == 0) WRITE(6,*) '2D seed solution not found: ', TRIM(fname_complete)
          ERROR STOP 1
       END IF
       CALL HDF5_group_open(file_id, 'simulation_parameters', group_id, ierr)
       CALL HDF5_string_reading(group_id, mod_ptr, 'model')
#ifndef TEMPERATURE
       CALL HDF5_group_open(group_id, 'switches', group_id2, ierr)
       CALL HDF5_integer_reading(group_id2, logrho_ptr, 'logrho')
       CALL HDF5_group_close(group_id2, ierr)
#else
       IF(switch%logrho) THEN
          logrho_ptr = 1
       ELSE
          logrho_ptr = 0
       ENDIF
#endif
       CALL HDF5_group_close(group_id, ierr)
       ! Check if the readed solution corresponds to the right model
       IF (simpar%model .NE. model_string) THEN
          WRITE (6, *) "Wrong model in loaded solution | Loaded model: ", model_string, " | Current model: ", simpar%model
          STOP
       ENDIF

       ! The seed contains the poloidal mesh before toroidal extrusion.
       CALL check_restart_mesh(.FALSE.)
       ALLOCATE (u_aux(Neq*N2d*Np2d))
       ALLOCATE (u_tilde_aux(Neq*Mesh%Nfaces*Mesh%Nnodesperface))
       ALLOCATE (u2D(Np2D*Neq))
       ALLOCATE (ut2D(refElPol%Nnodes1D*Neq))
       ALLOCATE (indu2D(Np2D*Neq))
       ALLOCATE (indu3D(Np*Neq))
       ALLOCATE (indufp(Np2D*Neq))
       ALLOCATE (induf2D(refElPol%Nnodes1D*Neq))
       ALLOCATE (induf3D(Nfl*Neq))
       ALLOCATE (indul(Np2D*Neq))
       ALLOCATE (indutl(refElPol%Nnodes1D*Neq))
       ALLOCATE (q_aux(Neq*N2d*Np2d*(Ndim - 1)))
       ALLOCATE (q2D(Np2D*Neq*(Ndim - 1)))
       ALLOCATE (q2D_add(Np2D, Ndim*Neq))
       ALLOCATE (indq2D(Np2D*Neq*(Ndim - 1)))
       ALLOCATE (indq3D(Np*Neq*Ndim))
       ALLOCATE (indql(Np2D*Neq*Ndim))
       ALLOCATE (ind_q_add(Neq*(Ndim - 1)))
       q2D_add = 0.
       ind_q_add = colint(tensorsumint((/(j, j=1, (ndim - 1))/), ndim*(/(i, i=0, (Neq - 1))/)))

       CALL load_restart_arrays(u_aux, q_aux, u_tilde_aux)
       CALL HDF5_close(file_id)

#ifdef PARALL
       WRITE (6, *) "Process: ", MPIvar%glob_id, "-- readed solution file: ", TRIM(ADJUSTL(fname_complete))
#else
       WRITE (6, *) "Readed solution file: ", TRIM(ADJUSTL(fname_complete))
#endif

       DO iel = 1, N2D
          indu2D = (iel - 1)*Np2d*Neq + (/(i, i=1, Np2d*Neq)/)
          u2D = u_aux(indu2D)
          indq2D = (iel - 1)*Np2d*Neq*(Ndim - 1) + (/(i, i=1, Np2d*Neq*(Ndim - 1))/)
          q2D = q_aux(indq2D)
          q2d_add(:, ind_q_add) = TRANSPOSE(RESHAPE(q2D, [(Ndim - 1)*Neq, Np2d]))

          DO itor = 1, ntorloc
             iel3 = (itor - 1)*N2d+iel
             indu3D = (iel3 - 1)*Np*Neq + (/(i, i=1, Np*Neq)/)
             indq3D = (iel3 - 1)*Np*Neq*Ndim + (/(i, i=1, Np*Neq*Ndim)/)
             dd = (itor - 1)*(N2D*Np2D+(Mesh%Nfaces - Mesh%Ndir)*Nfl)*Neq + (iel - 1)*Np2D*Neq
             indufp = dd + (/(i, i=1, Np2D*Neq)/)
             sol%u_tilde(indufp) = u2d
             DO it = 1, Np1d
                indul = (it - 1)*Np2D*Neq + (/(i, i=1, Np2D*Neq)/)
                sol%u(indu3D(indul)) = u2D
                indql = (it - 1)*Np2D*Neq*Ndim + (/(i, i=1, Np2D*Neq*Ndim)/)
                sol%q(indq3D(indql)) = RESHAPE(TRANSPOSE(q2d_add), (/Np2d*Neq*Ndim/))
             END DO
          END DO
       END DO

       DO iface = 1, Mesh%Nintfaces
          Fi = iface
          induf2D = (Fi - 1)*refElPol%Nnodes1D*Neq + (/(i, i=1, refElPol%Nnodes1D*Neq)/)
          ut2d = u_tilde_aux(induf2D)
          DO itor = 1, ntorloc
             dd = (itor - 1)*(N2D*Np2D+(Mesh%Nfaces - Mesh%Ndir)*Nfl)*Neq + (N2D*Np2D+(Fi - 1)*Nfl)*Neq
             induf3D = dd + (/(i, i=1, Nfl*Neq)/)
             DO it = 1, Np1d
                indutl = (it - 1)*refElPol%Nnodes1D*Neq + (/(i, i=1, refElPol%Nnodes1D*Neq)/)
                sol%u_tilde(induf3D(indutl)) = ut2d
             END DO
          END DO
       END DO

       DO iface = 1, Mesh%Nextfaces
          iel = Mesh%extfaces(iface, 1)
          ifa = Mesh%extfaces(iface, 2)
          IF (Mesh%Fdir(iel, ifa)) CYCLE
          Fi = iface + Mesh%Nintfaces
          induf2D = (Fi - 1)*refElPol%Nnodes1D*Neq + (/(i, i=1, refElPol%Nnodes1D*Neq)/)
          ut2d = u_tilde_aux(induf2D)
          DO itor = 1, ntorloc
             dd = (itor - 1)*(N2D*Np2D+(Mesh%Nfaces - Mesh%Ndir)*Nfl)*Neq + (N2D*Np2D+(Fi - 1)*Nfl)*Neq
             induf3D = dd + (/(i, i=1, Nfl*Neq)/)
             DO it = 1, Np1d
                indutl = (it - 1)*refElPol%Nnodes1D*Neq + (/(i, i=1, refElPol%Nnodes1D*Neq)/)
                sol%u_tilde(induf3D(indutl)) = ut2d
             END DO
          END DO
       END DO

#ifdef PARALL
       ! Add solution on toroidal ghost faces
       IF (MPIvar%ntor .GT. 1) THEN

          DO iel = 1, N2D
             indu2D = (iel - 1)*Np2d*Neq + (/(i, i=1, Np2d*Neq)/)
             u2D = u_aux(indu2D)
             dd = ntorloc*(N2D*Np2D+(Mesh%Nfaces - Mesh%Ndir)*Nfl)*Neq + (iel - 1)*Np2D*Neq
             indufp = dd + (/(i, i=1, Np2D*Neq)/)
             sol%u_tilde(indufp) = u2D
          END DO
       ENDIF
#endif

       WRITE (6, *) "Done!"

       DEALLOCATE (u_aux, u_tilde_aux, u2D, ut2D, indu2D, indu3D, indufp, induf2D, induf3D, indul, indutl)
       DEALLOCATE (q_aux, q2D, q2D_add, indq2D, indq3D, indql, ind_q_add)
    END IF

#else
    !*************************************
    !              2D case
    !*************************************

    CALL resolve_input_filename(fname, '.h5', fname_complete, ierr)
    IF (ierr /= 0) THEN
       IF (MPIvar%glob_id == 0) WRITE(6,*) 'Solution input file not found: ', TRIM(fname_complete)
       STOP 1
    ENDIF


    CALL HDF5_open(fname_complete, file_id, IERR)
    CALL HDF5_group_open(file_id, 'simulation_parameters', group_id, ierr)
    CALL HDF5_string_reading(group_id, mod_ptr, 'model')
#ifndef TEMPERATURE
    CALL HDF5_group_open(group_id, 'switches', group_id2, ierr)
    CALL HDF5_integer_reading(group_id2, logrho_ptr, 'logrho')
    CALL HDF5_group_close(group_id2, ierr)
#else
    IF(switch%logrho) THEN
       logrho_ptr = 1
    ELSE
       logrho_ptr = 0
    ENDIF
#endif
    CALL restore_restart_time(group_id)
    CALL HDF5_group_close(group_id, ierr)


    ! Check if the readed solution corresponds to the right model
    IF (simpar%model .NE. model_string) THEN
       WRITE (6, *) "Wrong model in loaded solution | Loaded model: ", model_string, " | Current model: ", simpar%model
       STOP
    ENDIF
    CALL HDF5_group_open(file_id, 'solution', group_id, ierr)
    CALL HDF5_array1D_reading(group_id, sol%u, 'u')
    CALL HDF5_array1D_reading(group_id, sol%u_tilde, 'u_tilde')
    CALL HDF5_array1D_reading(group_id, sol%q, 'q')
    CALL HDF5_group_close(group_id, ierr)

    CALL load_restart_geometry_reference(file_id)
    CALL HDF5_close(file_id)
#endif

    IF (switch%logrho .AND. logrho_ptr.EQ.0 ) THEN
       WRITE(6,*) "Readed solution without logrho but switch logrho set to true: "
       WRITE(6,*) "Computing log of density"
       ALLOCATE(uaux(SIZE(sol%u)/phys%neq,phys%neq))
       ALLOCATE(utaux(SIZE(sol%u_tilde)/phys%neq,phys%neq))
       ALLOCATE(qaux(SIZE(sol%q)/phys%neq/Ndim,phys%neq*Ndim))
       uaux = TRANSPOSE(RESHAPE(sol%u,[phys%neq,SIZE(sol%u)/phys%neq]))
       utaux = TRANSPOSE(RESHAPE(sol%u_tilde,[phys%neq,SIZE(sol%u_tilde)/phys%neq]))
       qaux = TRANSPOSE(RESHAPE(sol%q,[phys%neq*Ndim,SIZE(sol%q)/phys%neq/Ndim]))
       qaux(:,1:Ndim) = qaux(:,1:Ndim)/SPREAD(uaux(:,1),2,Ndim)
       uaux(:,1) = LOG(uaux(:,1))
       utaux(:,1) = LOG(utaux(:,1))
       sol%u = col(TRANSPOSE(uaux))
       sol%u_tilde = col(TRANSPOSE(utaux))
       sol%q = col(TRANSPOSE(qaux))
       DEALLOCATE(uaux,utaux,qaux)
    ELSEIF (.NOT.switch%logrho .AND. logrho_ptr.EQ.1 ) THEN
       WRITE(6,*) "Readed solution with logrho but switch logrho set to false: "
       WRITE(6,*) "Computing exp of density"
       ALLOCATE(uaux(SIZE(sol%u)/phys%neq,phys%neq))
       ALLOCATE(utaux(SIZE(sol%u_tilde)/phys%neq,phys%neq))
       ALLOCATE(qaux(SIZE(sol%q)/phys%neq/Ndim,phys%neq*Ndim))
       uaux = TRANSPOSE(RESHAPE(sol%u,[phys%neq,SIZE(sol%u)/phys%neq]))
       utaux = TRANSPOSE(RESHAPE(sol%u_tilde,[phys%neq,SIZE(sol%u_tilde)/phys%neq]))
       qaux = TRANSPOSE(RESHAPE(sol%q,[phys%neq*Ndim,SIZE(sol%q)/phys%neq/Ndim]))
       uaux(:,1) = EXP(uaux(:,1))
       utaux(:,1) = EXP(utaux(:,1))
       qaux(:,1:Ndim) = qaux(:,1:Ndim)*SPREAD(uaux(:,1),2,Ndim)
       sol%u = col(TRANSPOSE(uaux))
       sol%u_tilde = col(TRANSPOSE(utaux))
       sol%q = col(TRANSPOSE(qaux))
       DEALLOCATE(uaux,utaux,qaux)
    ENDIF


    ! Message to confirm succesful reading of file
    IF (MPIvar%glob_id .EQ. 0) THEN
       PRINT *, 'Solution read from file: ', TRIM(ADJUSTL(fname_complete))
       PRINT *, '        '
    END IF

#ifdef TOR3D
  CONTAINS

    SUBROUTINE check_restart_mesh(extruded)
      LOGICAL, INTENT(IN) :: extruded
      LOGICAL :: has_mesh
      INTEGER :: status, saved_ndir
      INTEGER, POINTER :: connectivity(:,:)
      REAL*8, ALLOCATABLE :: coordinates(:,:), angles(:)
      REAL*8, PARAMETER :: tolerance = 1.d-12

      ! Older root-only files have no mesh metadata to compare.
      CALL H5Lexists_f(file_id, 'mesh', has_mesh, status)
      IF (status /= 0) ERROR STOP 'Cannot inspect restart mesh'
      IF (.NOT. has_mesh) THEN
         IF (MPIvar%glob_id == 0) PRINT *, 'Restart has no mesh metadata. Mesh compatibility is unchecked.'
         RETURN
      ENDIF
      IF (extruded) THEN
         ALLOCATE(angles(SIZE(Mesh%toroidal)))
         CALL HDF5_array1D_reading(file_id, angles, 'mesh/toroidal', status, check_shape=.TRUE.)
         IF (status /= 0) ERROR STOP 'Cannot read matching toroidal restart grid'
         IF (.NOT. ALL(ABS(angles-Mesh%toroidal) <= tolerance)) ERROR STOP 'Toroidal restart angles do not match'
      ENDIF
      CALL check_mesh_shape('mesh/X', SHAPE(Mesh%X))
      ALLOCATE(coordinates(SIZE(Mesh%X,1), SIZE(Mesh%X,2)))
      CALL HDF5_array2D_reading(file_id, coordinates, 'mesh/X', status)
      IF (status /= 0) ERROR STOP 'Cannot read restart coordinates'
      IF (.NOT. ALL(ABS(coordinates-Mesh%X*phys%lscale) <= tolerance)) ERROR STOP 'Restart coordinates do not match'
      CALL check_mesh_shape('mesh/T', SHAPE(Mesh%T))
      ALLOCATE(connectivity(SIZE(Mesh%T,1), SIZE(Mesh%T,2)))
      CALL HDF5_array2D_reading_int(file_id, connectivity, 'mesh/T', status)
      IF (status /= 0) ERROR STOP 'Cannot read restart connectivity'
      IF (ANY(connectivity /= Mesh%T)) ERROR STOP 'Restart connectivity does not match'
      DEALLOCATE(connectivity)

      ! The trace uses face IDs and excludes Dirichlet faces. Reordering
      ! boundary records can change those IDs without changing X or T.
      CALL check_mesh_shape('mesh/F', SHAPE(Mesh%F))
      ALLOCATE(connectivity(SIZE(Mesh%F,1), SIZE(Mesh%F,2)))
      CALL HDF5_array2D_reading_int(file_id, connectivity, 'mesh/F', status)
      IF (status /= 0) ERROR STOP 'Cannot read restart face numbering'
      IF (ANY(connectivity /= Mesh%F)) ERROR STOP 'Restart face numbering does not match'
      DEALLOCATE(connectivity)
      CALL check_mesh_shape('mesh/Ndir', [1])
      CALL HDF5_integer_reading(file_id, saved_ndir, 'mesh/Ndir', status)
      IF (status /= 0) ERROR STOP 'Cannot read restart Dirichlet face count'
      IF (saved_ndir /= Mesh%Ndir) ERROR STOP 'Restart Dirichlet face count does not match'
    END SUBROUTINE check_restart_mesh

    SUBROUTINE check_mesh_shape(dataset, expected)
      CHARACTER(*), INTENT(IN) :: dataset
      INTEGER, INTENT(IN) :: expected(:)
      INTEGER(HSIZE_T), ALLOCATABLE :: dimensions(:)
      INTEGER :: status

      CALL HDF5_dataset_shape(file_id, dataset, dimensions, status)
      IF (status /= 0) ERROR STOP 'Cannot read restart mesh dimensions'
      IF (SIZE(dimensions) /= SIZE(expected)) ERROR STOP 'Invalid rank for restart mesh data'
      IF (ANY(dimensions /= expected)) ERROR STOP 'Restart mesh dimensions do not match'
    END SUBROUTINE check_mesh_shape

    SUBROUTINE load_restart_arrays(u, q, u_tilde)
      REAL*8, INTENT(OUT) :: u(:), q(:), u_tilde(:)
      LOGICAL :: has_solution_group
      CHARACTER(LEN=:), ALLOCATABLE :: prefix, dataset
      INTEGER :: status

      ! Older restart files stored the fields at the root.
      CALL H5Lexists_f(file_id, 'solution', has_solution_group, status)
      IF (status /= 0) THEN
         WRITE (*, *) 'Cannot locate toroidal restart fields in ', TRIM(fname_complete)
         ERROR STOP 1
      END IF
      prefix = ''
      IF (has_solution_group) prefix = 'solution/'

      read_arrays: BLOCK
         dataset = prefix//'u'
         CALL HDF5_array1D_reading(file_id, u, dataset, status, check_shape=.true.)
         IF (status /= 0) EXIT read_arrays
         dataset = prefix//'q'
         CALL HDF5_array1D_reading(file_id, q, dataset, status, check_shape=.true.)
         IF (status /= 0) EXIT read_arrays
         dataset = prefix//'u_tilde'
         CALL HDF5_array1D_reading(file_id, u_tilde, dataset, status, check_shape=.true.)
         IF (status == 0) RETURN
      END BLOCK read_arrays

      WRITE (*, *) 'Cannot read toroidal restart field ', dataset, ' from ', TRIM(fname_complete)
      ERROR STOP 1
    END SUBROUTINE load_restart_arrays

#endif
  ENDSUBROUTINE HDF5_load_solution

  SUBROUTINE restore_restart_time(group_id)
    INTEGER(HID_T), INTENT(IN) :: group_id
    INTEGER(HID_T) :: group_id2
    INTEGER :: ierr, it, saved_ME
    REAL*8 :: t

    IF (.NOT. time%legacy_input) THEN
       CALL load_physical_checkpoint(group_id)
    ELSEIF (switch%ME) THEN
       CALL HDF5_group_open(group_id, 'switches', group_id2, ierr)
       CALL HDF5_integer_reading(group_id2, saved_ME, 'ME')
       CALL HDF5_group_close(group_id2, ierr)
       CALL HDF5_group_open(group_id, 'time', group_id2, ierr)
       CALL HDF5_integer_reading(group_id2, it, 'Current_time_step_number')
       CALL HDF5_real_reading(group_id2, t, 'Current_time')
       ! Preserve static step-1 bootstrap initialization, but restore a real
       ! ME checkpoint at step 1 just as any later ME checkpoint.
       IF (saved_ME .NE. 0 .OR. it .GT. 1) THEN
          IF (it .LT. 0 .OR. it .GT. SIZE(sol%time)) THEN
             IF (MPIvar%glob_id .EQ. 0) THEN
                WRITE (6, *) 'ME restart step ', it, ' is outside [0, nts = ', SIZE(sol%time), ']'
             ENDIF
             STOP 1
          ENDIF
          time%it = it
          time%ik = it
          time%t = t
          sol%Nt = it
          IF (it .GT. 0) sol%time(it) = t
       END IF
       CALL HDF5_group_close(group_id2, ierr)
       CALL load_feedback_state(group_id)
    END IF
  END SUBROUTINE restore_restart_time

  SUBROUTINE save_equilibrium_position(time_group)
    INTEGER(HID_T), INTENT(IN) :: time_group
    INTEGER :: left, right
    REAL*8 :: fraction

    CALL magnetic_input_position(left, right, fraction)
    IF (left < 0) RETURN
    CALL HDF5_integer_saving(time_group, left, 'Equilibrium_frame_left')
    CALL HDF5_integer_saving(time_group, right, 'Equilibrium_frame_right')
    CALL HDF5_real_saving(time_group, fraction, 'Equilibrium_fraction')
  END SUBROUTINE save_equilibrium_position

  SUBROUTINE save_time_step_state(time_group)
    INTEGER(HID_T), INTENT(IN) :: time_group

    CALL HDF5_logical_saving(time_group, time%newton_predictor, 'Newton_predictor')
    CALL HDF5_real_saving(time_group, time%newton_predictor_rate_limit, 'Newton_predictor_rate_limit')
    IF (time%mode == 'adaptive') THEN
         CALL HDF5_real_saving(time_group, time%dt_next*simpar%refval_time, 'Proposed_time_step_seconds')
         CALL save_timestep_growth(time_group)
    ENDIF
    IF (time%mode == 'prescribed' .AND. ALLOCATED(time%pending_times)) THEN
       IF (SIZE(time%pending_times) > 0) &
            CALL HDF5_array1D_saving(time_group, time%pending_times*simpar%refval_time, &
                 SIZE(time%pending_times), 'Pending_time_targets_seconds')
    ENDIF
  END SUBROUTINE save_time_step_state

  SUBROUTINE load_time_step_state(group_id)
    USE, INTRINSIC :: ieee_arithmetic, ONLY: ieee_is_finite
    INTEGER(HID_T), INTENT(IN) :: group_id
    REAL*8 :: proposed_dt
    REAL*8, ALLOCATABLE :: pending_seconds(:)
    INTEGER :: ierr, count
    LOGICAL :: exists

    IF (time%mode == 'adaptive') THEN
       CALL H5Lexists_f(group_id, 'time/Proposed_time_step_seconds', exists, ierr)
       IF (.NOT. exists) RETURN ! Old checkpoints retain the configured dt0 proposal.
       CALL read_checkpoint_real(group_id, 'time/Proposed_time_step_seconds', proposed_dt)
       IF (.NOT. ieee_is_finite(proposed_dt)) &
            CALL abort_on_checkpoint_error(-1, 'Saved proposed timestep must be finite and positive')
       IF (proposed_dt <= 0.d0) &
            CALL abort_on_checkpoint_error(-1, 'Saved proposed timestep must be finite and positive')
       time%dt_next = proposed_dt/simpar%refval_time
       IF (time%dt_max > 0.d0) time%dt_next = MIN(time%dt_next,time%dt_max)
       CALL load_timestep_growth(group_id)
    ELSEIF (time%mode == 'prescribed' .AND. time%dt_reduce_on_failure) THEN
       CALL H5Lexists_f(group_id, 'time/Pending_time_targets_seconds', exists, ierr)
       IF (.NOT. exists) RETURN
       CALL HDF5_real_vector_reading(group_id, 'time/Pending_time_targets_seconds', pending_seconds, ierr)
       CALL abort_on_checkpoint_error(ierr, 'Cannot read pending timestep targets')
       IF (ANY(.NOT. ieee_is_finite(pending_seconds))) &
            CALL abort_on_checkpoint_error(-1, 'Pending timestep targets must be finite')
       IF (ANY(pending_seconds <= time%t*simpar%refval_time)) &
            CALL abort_on_checkpoint_error(-1, 'Pending timestep targets must follow the accepted time')
       count = SIZE(pending_seconds)
       IF (count > 1) THEN
          IF (ANY(pending_seconds(:count-1) <= pending_seconds(2:))) &
               CALL abort_on_checkpoint_error(-1, 'Pending timestep targets must be stored in decreasing order')
       ENDIF
       time%pending_times = pending_seconds/simpar%refval_time
    ENDIF
  END SUBROUTINE load_time_step_state

  SUBROUTINE save_timestep_growth(time_group)
    INTEGER(HID_T), INTENT(IN) :: time_group
    INTEGER(HID_T) :: history_group
    INTEGER :: ierr

    IF (.NOT. time%dt_grow_on_easy .OR. time%growth%nr_iterations == 0) RETURN
    CALL HDF5_group_create('Growth_history', time_group, history_group, ierr)
    CALL HDF5_integer_saving(history_group, time%growth%easy_steps, 'easy_steps')
    CALL HDF5_integer_saving(history_group, time%growth%nr_iterations, 'newton_iterations')
    CALL HDF5_real_saving(history_group, time%growth%first_error, 'first_newton_error')
    CALL HDF5_real_saving(history_group, time%growth%dt*simpar%refval_time, 'step_seconds')
    CALL HDF5_group_close(history_group, ierr)
  END SUBROUTINE save_timestep_growth

  SUBROUTINE load_timestep_growth(group_id)
    USE, INTRINSIC :: ieee_arithmetic, ONLY: ieee_is_finite
    INTEGER(HID_T), INTENT(IN) :: group_id
    INTEGER(HID_T) :: history_group
    INTEGER :: ierr
    REAL*8 :: seconds
    LOGICAL :: exists

    IF (.NOT. time%dt_grow_on_easy) RETURN
    CALL H5Lexists_f(group_id, 'time/Growth_history', exists, ierr)
    IF (.NOT. exists) RETURN
    CALL HDF5_group_open(group_id, 'time/Growth_history', history_group, ierr)
    CALL abort_on_checkpoint_error(ierr, 'Cannot read timestep growth history')
    CALL HDF5_integer_reading(history_group, time%growth%easy_steps, 'easy_steps', ierr)
    CALL abort_on_checkpoint_error(ierr, 'Cannot read growth easy-step count')
    CALL HDF5_integer_reading(history_group, time%growth%nr_iterations, 'newton_iterations', ierr)
    CALL abort_on_checkpoint_error(ierr, 'Cannot read previous Newton iteration count')
    CALL read_checkpoint_real(history_group, 'first_newton_error', time%growth%first_error)
    CALL read_checkpoint_real(history_group, 'step_seconds', seconds)
    CALL HDF5_group_close(history_group, ierr)
    IF (time%growth%easy_steps < 0 .OR. time%growth%nr_iterations < 1 .OR. &
        .NOT. ieee_is_finite(seconds) .OR. seconds <= 0.d0 .OR. &
        .NOT. ieee_is_finite(time%growth%first_error) .OR. time%growth%first_error < 0.d0) &
         CALL abort_on_checkpoint_error(-1, 'Invalid timestep growth history')
    time%growth%easy_steps = MIN(time%growth%easy_steps,time%dt_growth_easy_steps-1)
    time%growth%dt = seconds/simpar%refval_time
  END SUBROUTINE load_timestep_growth

  SUBROUTINE save_feedback_state(physics_group)
    INTEGER(HID_T), INTENT(IN) :: physics_group

    IF (switch%target_variable /= 0) THEN
       CALL save_feedback_chords(physics_group)
       CALL HDF5_real_saving(physics_group, phys%feedback_propotional_gain,'feedback_propotional_gain')
       CALL HDF5_real_saving(physics_group, phys%feedback_integral_gain,'feedback_integral_gain')
       CALL HDF5_real_saving(physics_group, phys%feedback_derivative_gain,'feedback_derivative_gain')
       CALL HDF5_real_saving(physics_group, phys%n_li,'n_li')
       CALL HDF5_real_saving(physics_group, phys%feedback_integral_error,'feedback_integral_error')
       CALL HDF5_real_saving(physics_group, phys%feedback_previous_error,'feedback_previous_error')
       CALL save_feedback_derivative_history(physics_group, 'feedback_derivative', phys%feedback_derivative_history)
       IF (switch%target_variable == 3) THEN
          CALL HDF5_real_saving(physics_group, phys%feedback_propotional_gain_xpr,'feedback_propotional_gain_xpr')
          CALL HDF5_real_saving(physics_group, phys%feedback_integral_gain_xpr,'feedback_integral_gain_xpr')
          CALL HDF5_real_saving(physics_group, phys%feedback_derivative_gain_xpr,'feedback_derivative_gain_xpr')
          CALL HDF5_real_saving(physics_group, phys%feedback_integral_error_xpr,'feedback_integral_error_xpr')
          CALL HDF5_real_saving(physics_group, phys%feedback_previous_error_xpr,'feedback_previous_error_xpr')
          CALL save_feedback_derivative_history(physics_group, 'feedback_derivative_xpr', &
               phys%feedback_derivative_history_xpr)
       ENDIF
    ENDIF
  END SUBROUTINE save_feedback_state

  SUBROUTINE load_feedback_state(group_id)
    INTEGER(HID_T), INTENT(IN) :: group_id
    INTEGER(HID_T) :: group_id2
    INTEGER :: ierr, n_impurities_saved
    LOGICAL :: saved_n_li
    REAL*8, POINTER :: impurity_concentrations_saved(:) => NULL()

    IF (switch%target_variable /= 0) THEN
      CALL HDF5_group_open(group_id, 'physics', group_id2, ierr)
      CALL abort_on_checkpoint_error(ierr, 'Cannot read checkpoint feedback group')
      ! Startup no longer evaluates feedback before saving the accepted state.
      phys%n_li = 0.d0
      CALL H5Lexists_f(group_id2, 'n_li', saved_n_li, ierr)
      IF (saved_n_li) CALL read_checkpoint_real(group_id2, 'n_li', phys%n_li)
      IF (switch%target_variable == 1) THEN
         CALL read_checkpoint_real(group_id2, 'puff', phys%puff)
      ELSEIF (switch%target_variable == 2) THEN
         CALL read_checkpoint_real(group_id2, 'recycling', phys%Re)
      ELSEIF (switch%target_variable == 3) THEN
         CALL read_checkpoint_real(group_id2, 'puff', phys%puff)
         IF (switch%impurity_radiation) THEN
            CALL HDF5_integer_reading(group_id2, n_impurities_saved, 'n_impurities')
            IF (n_impurities_saved > 0) THEN
               ALLOCATE(impurity_concentrations_saved(n_impurities_saved))
               CALL HDF5_array1D_reading(group_id2, impurity_concentrations_saved, 'impurity_concentrations')
               phys%impurity_concentrations(1) = impurity_concentrations_saved(1)
               DEALLOCATE(impurity_concentrations_saved)
               NULLIFY(impurity_concentrations_saved)
            ENDIF
         ENDIF
      ENDIF

      IF (time%it .GT. 0) THEN
         CALL read_checkpoint_real(group_id2, 'feedback_integral_error', phys%feedback_integral_error)
         CALL read_checkpoint_real(group_id2, 'feedback_previous_error', phys%feedback_previous_error)
         CALL load_feedback_derivative_history(group_id, group_id2, 'feedback_derivative', &
              phys%feedback_derivative_history, phys%feedback_previous_error, .FALSE.)
         IF (switch%target_variable == 3) THEN
            CALL read_checkpoint_real(group_id2, 'feedback_integral_error_xpr', phys%feedback_integral_error_xpr)
            CALL read_checkpoint_real(group_id2, 'feedback_previous_error_xpr', phys%feedback_previous_error_xpr)
            CALL load_feedback_derivative_history(group_id, group_id2, 'feedback_derivative_xpr', &
                 phys%feedback_derivative_history_xpr, phys%feedback_previous_error_xpr, .TRUE.)
         ENDIF
      ENDIF
      CALL HDF5_group_close(group_id2, ierr)
    ENDIF
  END SUBROUTINE load_feedback_state

  SUBROUTINE save_gaussian_sources(physics_group, sources)
    INTEGER(HID_T), INTENT(IN) :: physics_group
    TYPE(Gaussian_source), INTENT(IN) :: sources(:)
    INTEGER(HID_T) :: group_id
    INTEGER :: n, ierr

    n = SIZE(sources)
    CALL HDF5_group_create('gaussian_sources', physics_group, group_id, ierr)
    CALL HDF5_array1D_saving(group_id, sources%dr, n, 'dr_m')
    CALL HDF5_array1D_saving(group_id, sources%dz, n, 'dz_m')
    IF (ANY(sources%r_center > 0.d0)) THEN
       CALL HDF5_array1D_saving(group_id, sources%r_center, n, 'r_center_m')
       CALL HDF5_array1D_saving(group_id, sources%z_center, n, 'z_center_m')
    ENDIF
    CALL HDF5_array1D_saving(group_id, sources%sigmar, n, 'sigmar_m')
    CALL HDF5_array1D_saving(group_id, sources%sigmaz, n, 'sigmaz_m')
    CALL HDF5_array1D_saving(group_id, sources%particle_rate, n, 'particle_rate_s-1')
    CALL HDF5_array1D_saving(group_id, sources%parallel_force, n, 'parallel_force_N')
    CALL HDF5_array1D_saving(group_id, sources%ion_power, n, 'ion_power_W')
    CALL HDF5_array1D_saving(group_id, sources%electron_power, n, 'electron_power_W')
    CALL HDF5_array1D_saving(group_id, sources%neutral_particle_rate, n, 'neutral_particle_rate_s-1')
    CALL HDF5_array1D_saving(group_id, sources%neutral_parallel_force, n, 'neutral_parallel_force_N')
    CALL HDF5_group_close(group_id, ierr)
  END SUBROUTINE save_gaussian_sources

  SUBROUTINE save_feedback_derivative_history(physics_group, name, history)
    INTEGER(HID_T), INTENT(IN) :: physics_group
    CHARACTER(LEN=*), INTENT(IN) :: name
    TYPE(Feedback_derivative_history_type), INTENT(IN) :: history
    INTEGER(HID_T) :: group_id
    INTEGER :: ierr

    CALL HDF5_group_create(name, physics_group, group_id, ierr)
    CALL HDF5_logical_saving(group_id, history%initialized, 'initialized')
    CALL HDF5_real_saving(group_id, history%target, 'target')
    CALL HDF5_real_saving(group_id, history%measurement, 'measurement')
    CALL HDF5_real_saving(group_id, history%measurement_time, 'measurement_time_seconds')
    CALL HDF5_group_close(group_id, ierr)
  END SUBROUTINE save_feedback_derivative_history

  SUBROUTINE load_feedback_derivative_history(simulation_group, physics_group, name, history, previous_error, xpr)
    USE, INTRINSIC :: ieee_arithmetic, ONLY: ieee_is_finite
    INTEGER(HID_T), INTENT(IN) :: simulation_group, physics_group
    CHARACTER(LEN=*), INTENT(IN) :: name
    TYPE(Feedback_derivative_history_type), INTENT(OUT) :: history
    REAL*8, INTENT(IN) :: previous_error
    LOGICAL, INTENT(IN) :: xpr
    INTEGER(HID_T) :: group_id
    INTEGER :: ierr, initialized
    REAL*8 :: previous_dt, saved_scale
    LOGICAL :: exists

    history = Feedback_derivative_history_type()
    CALL H5Lexists_f(physics_group, name, exists, ierr)
    IF (exists) THEN
       CALL HDF5_group_open(physics_group, name, group_id, ierr)
       CALL HDF5_integer_reading(group_id, initialized, 'initialized', ierr)
       CALL abort_on_checkpoint_error(ierr, 'Cannot read derivative-history initialization')
       history%initialized = initialized /= 0
       CALL read_checkpoint_real(group_id, 'target', history%target)
       CALL read_checkpoint_real(group_id, 'measurement', history%measurement)
       CALL read_checkpoint_real(group_id, 'measurement_time_seconds', history%measurement_time)
       CALL HDF5_group_close(group_id, ierr)
    ELSE
       CALL H5Lexists_f(simulation_group, 'time/Current_time_step', exists, ierr)
       IF (exists) THEN
          CALL read_checkpoint_real(simulation_group, 'time/Current_time_step', previous_dt)
          saved_scale = simpar%refval_time
          CALL H5Lexists_f(simulation_group, 'adimensionalization/time_scale', exists, ierr)
          IF (exists) CALL read_checkpoint_real(simulation_group, 'adimensionalization/time_scale', saved_scale)
          previous_dt = previous_dt*saved_scale
          IF (ieee_is_finite(previous_dt) .AND. previous_dt > 0.d0) &
               CALL reconstruct_feedback_derivative_history(history, previous_error, previous_dt, xpr)
       ENDIF
       IF (MPIvar%glob_id == 0) THEN
          IF (history%initialized) THEN
             WRITE(6,*) 'Reconstructed legacy derivative history from saved timestep and current target curve: ', name
          ELSE
             WRITE(6,*) 'Checkpoint has no usable derivative timing; first derivative contribution is zero: ', name
          ENDIF
       ENDIF
    ENDIF
    IF (history%initialized) THEN
       IF (.NOT. ALL(ieee_is_finite([history%target, history%measurement, history%measurement_time]))) &
            CALL abort_on_checkpoint_error(-1, 'Derivative history must be finite')
       IF (history%measurement_time >= time%t*simpar%refval_time) &
            CALL abort_on_checkpoint_error(-1, 'Derivative measurement must precede the accepted checkpoint time')
    ENDIF
  END SUBROUTINE load_feedback_derivative_history

  LOGICAL FUNCTION checkpoint_uses_physical_time(group_id) RESULT(physical)
    INTEGER(HID_T), INTENT(IN) :: group_id
    INTEGER :: ierr, saved_flag, saved_steady, saved_pseudo, saved_me
    LOGICAL :: exists, has_steady, has_pseudo

    CALL H5Lexists_f(group_id, 'time/Physical_time_evolution', exists, ierr)
    IF (exists) THEN
       CALL HDF5_integer_reading(group_id, saved_flag, 'time/Physical_time_evolution', ierr)
       CALL abort_on_checkpoint_error(ierr, 'Cannot read checkpoint time classification')
       physical = saved_flag /= 0
       RETURN
    ENDIF
    CALL H5Lexists_f(group_id, 'switches/steady', has_steady, ierr)
    CALL H5Lexists_f(group_id, 'switches/psdtime', has_pseudo, ierr)
    saved_steady = 0
    saved_pseudo = 0
    saved_me = 0
    IF (has_steady) CALL HDF5_integer_reading(group_id, saved_steady, 'switches/steady')
    IF (has_pseudo) CALL HDF5_integer_reading(group_id, saved_pseudo, 'switches/psdtime')
    IF (saved_steady /= 0 .OR. saved_pseudo /= 0) THEN
       physical = .FALSE.
    ELSEIF (has_steady .AND. has_pseudo) THEN
       physical = .TRUE.
    ELSE
       CALL H5Lexists_f(group_id, 'switches/ME', exists, ierr)
       IF (exists) CALL HDF5_integer_reading(group_id, saved_me, 'switches/ME')
       physical = saved_me /= 0
    ENDIF
  END FUNCTION checkpoint_uses_physical_time

  SUBROUTINE load_physical_checkpoint(group_id)
    USE time_stepping, ONLY: ensure_time_history_capacity
    USE, INTRINSIC :: ieee_arithmetic, ONLY: ieee_is_finite
    INTEGER(HID_T), INTENT(IN) :: group_id
    INTEGER :: step, ierr
    REAL*8 :: seconds, saved_scale, saved_dt, tolerance
    LOGICAL :: exists

    IF (.NOT. checkpoint_uses_physical_time(group_id)) THEN
       IF (MPIvar%glob_id == 0) WRITE(6,*) 'Initializing physical run from saved plasma at t_start [s]: ', &
            time%t*simpar%refval_time
       RETURN
    ENDIF
    CALL HDF5_integer_reading(group_id, step, 'time/Current_time_step_number', ierr)
    CALL abort_on_checkpoint_error(ierr, 'Cannot read accepted checkpoint step')
    IF (step < 0) CALL abort_on_checkpoint_error(-1, 'Checkpoint accepted step must be non-negative')
    saved_scale = simpar%refval_time
    CALL H5Lexists_f(group_id, 'adimensionalization/time_scale', exists, ierr)
    IF (exists) THEN
       CALL read_checkpoint_real(group_id, 'adimensionalization/time_scale', saved_scale)
       IF (.NOT. ieee_is_finite(saved_scale) .OR. saved_scale <= 0.d0) &
            CALL abort_on_checkpoint_error(-1, 'Checkpoint time scale must be finite and positive')
    ENDIF
    CALL H5Lexists_f(group_id, 'time/Current_time_seconds', exists, ierr)
    IF (exists) THEN
       CALL HDF5_real_reading(group_id, seconds, 'time/Current_time_seconds', ierr)
       CALL abort_on_checkpoint_error(ierr, 'Cannot read physical checkpoint time')
    ELSE
       CALL HDF5_real_reading(group_id, seconds, 'time/Current_time', ierr)
       CALL abort_on_checkpoint_error(ierr, 'Cannot read legacy checkpoint time')
       seconds = seconds*saved_scale
    ENDIF
    IF (.NOT. ieee_is_finite(seconds)) CALL abort_on_checkpoint_error(-1, 'Checkpoint physical time must be finite')
    tolerance = 64*EPSILON(seconds)*MAX(1.d0, ABS(seconds), ABS(time%t_final*simpar%refval_time))
    IF (seconds > time%t_final*simpar%refval_time+tolerance) &
         CALL abort_on_checkpoint_error(-1, 'Checkpoint physical time exceeds t_final')
    CALL ensure_time_history_capacity(step)
    time%it = step
    time%ik = step
    time%t = seconds/simpar%refval_time
    time%t_target = time%t
    CALL H5Lexists_f(group_id, 'time/Current_time_step', exists, ierr)
    IF (exists) THEN
       CALL read_checkpoint_real(group_id, 'time/Current_time_step', saved_dt)
       IF (.NOT. ieee_is_finite(saved_dt)) &
            CALL abort_on_checkpoint_error(-1, 'Checkpoint accepted timestep must be finite and positive')
       IF (step > 0) THEN
          IF (saved_dt <= 0.d0) &
               CALL abort_on_checkpoint_error(-1, 'Checkpoint accepted timestep must be finite and positive')
       ELSE
          IF (saved_dt < 0.d0) &
               CALL abort_on_checkpoint_error(-1, 'Checkpoint accepted timestep must be finite and positive')
       ENDIF
       time%dt = saved_dt*saved_scale/simpar%refval_time
    ENDIF
    sol%Nt = step
    IF (step > 0) sol%time(step) = time%t
    CALL load_time_step_state(group_id)
    CALL load_feedback_state(group_id)
    IF (MPIvar%glob_id == 0) WRITE(6,*) 'Continuing physical checkpoint at time [s], accepted step: ', seconds, step
  END SUBROUTINE load_physical_checkpoint

  SUBROUTINE read_checkpoint_real(group_id, dataset, value)
    INTEGER(HID_T), INTENT(IN) :: group_id
    CHARACTER(LEN=*), INTENT(IN) :: dataset
    REAL*8, INTENT(OUT) :: value
    INTEGER :: ierr

    CALL HDF5_real_reading(group_id, value, dataset, ierr)
    CALL abort_on_checkpoint_error(ierr, 'Cannot read checkpoint value: '//dataset)
  END SUBROUTINE read_checkpoint_real

  SUBROUTINE abort_on_checkpoint_error(ierr, message)
    INTEGER, INTENT(IN) :: ierr
    CHARACTER(LEN=*), INTENT(IN) :: message

    IF (ierr == 0) RETURN
    IF (MPIvar%glob_id == 0) WRITE(6,*) 'Checkpoint input error: ', TRIM(message)
    STOP 1
  END SUBROUTINE abort_on_checkpoint_error

  SUBROUTINE load_restart_geometry_reference(file_id)
    INTEGER(HID_T), INTENT(IN) :: file_id
    INTEGER(HID_T) :: magnetic_group_id
    INTEGER :: ierr
    LOGICAL :: exists
    REAL*8 :: psi_lcfs, r_axis, z_axis, a_minor

    CALL H5Lexists_f(file_id, 'magnetic/psiSep', exists, ierr)
    IF (ierr /= 0 .OR. .NOT. exists) RETURN
    CALL H5Lexists_f(file_id, 'magnetic/r_axis', exists, ierr)
    IF (ierr /= 0 .OR. .NOT. exists) RETURN
    CALL H5Lexists_f(file_id, 'magnetic/z_axis', exists, ierr)
    IF (ierr /= 0 .OR. .NOT. exists) RETURN
    CALL H5Lexists_f(file_id, 'magnetic/a_minor', exists, ierr)
    IF (ierr /= 0 .OR. .NOT. exists) RETURN
    CALL HDF5_group_open(file_id, 'magnetic', magnetic_group_id, ierr)
    IF (ierr /= 0) RETURN
    CALL HDF5_real_reading(magnetic_group_id, psi_lcfs, 'psiSep')
    CALL HDF5_real_reading(magnetic_group_id, r_axis, 'r_axis')
    CALL HDF5_real_reading(magnetic_group_id, z_axis, 'z_axis')
    CALL HDF5_real_reading(magnetic_group_id, a_minor, 'a_minor')
    CALL HDF5_group_close(magnetic_group_id, ierr)
    IF (ierr == 0) THEN
       CALL set_restart_geometry_reference(psi_lcfs, r_axis, z_axis, a_minor)
    ENDIF
  END SUBROUTINE load_restart_geometry_reference

  !**********************************************************************
  ! Save HDG matrix (CSR) in HDF5 file format
  !**********************************************************************
  SUBROUTINE HDF5_save_CSR_matrix(fname)

    IMPLICIT NONE

    CHARACTER(LEN=*) :: fname
    CHARACTER(70)  :: npr, nid
    INTEGER :: ierr
    CHARACTER(len=1000) :: fname_complete
    INTEGER(HID_T) :: file_id

    IF (MPIvar%glob_size .GT. 1) THEN
       WRITE (nid, *) MPIvar%glob_id + 1
       WRITE (npr, *) MPIvar%glob_size
       fname_complete = TRIM(ADJUSTL(fname))//'_'//TRIM(ADJUSTL(nid))//'_'//TRIM(ADJUSTL(npr))//'.h5'
    ELSE
       fname_complete = TRIM(ADJUSTL(fname))//'.h5'
    END IF
    CALL HDF5_create(fname_complete, file_id, ierr)
    CALL HDF5_integer_saving(file_id, MatK%n, 'n')
    CALL HDF5_integer_saving(file_id, MatK%nnz, 'nnz')
    CALL HDF5_array1D_saving_int(file_id, MatK%cols, MatK%nnz, 'cols')
    CALL HDF5_array1D_saving_int(file_id, MatK%rowptr, MatK%n + 1, 'rowptr')
    CALL HDF5_array1D_saving_int(file_id, MatK%loc2glob, MatK%n, 'loc2glob')
    CALL HDF5_array1D_saving(file_id, MatK%vals, MatK%nnz, 'vals')
    CALL HDF5_close(file_id)
    ! Message to confirm succesful creation and filling of file
    IF (MPIvar%glob_id.EQ.0) THEN
       PRINT*,'Output written to file ', TRIM(ADJUSTL(fname_complete))
       PRINT*,'        '
    END IF

  ENDSUBROUTINE HDF5_save_CSR_matrix

  !**********************************************************************
  ! Save HDG vector (CSR) in HDF5 file format
  !**********************************************************************
  SUBROUTINE HDF5_save_CSR_vector(fname)

    IMPLICIT NONE

    CHARACTER(LEN=*) :: fname
    CHARACTER(70)  :: npr, nid
    INTEGER :: ierr
    CHARACTER(len=1000) :: fname_complete
    INTEGER(HID_T) :: file_id

    IF (MPIvar%glob_size .GT. 1) THEN
       WRITE (nid, *) MPIvar%glob_id + 1
       WRITE (npr, *) MPIvar%glob_size
       fname_complete = TRIM(ADJUSTL(fname))//'_'//TRIM(ADJUSTL(nid))//'_'//TRIM(ADJUSTL(npr))//'.h5'
    ELSE
       fname_complete = TRIM(ADJUSTL(fname))//'.h5'
    END IF
    CALL HDF5_create(fname_complete, file_id, ierr)
    CALL HDF5_integer_saving(file_id, rhs%n, 'n')
    CALL HDF5_array1D_saving_int(file_id, rhs%loc2glob, rhs%n, 'loc2glob')
    CALL HDF5_array1D_saving(file_id, rhs%vals, rhs%n, 'vals')
    CALL HDF5_close(file_id)
    ! Message to confirm succesful creation and filling of file
    !      IF (MPIvar%glob_id.eq.0) THEN
    !                                                   print*,'Output written to file ', trim(adjustl(fname_complete))
    !                                                   print*,'        '
    !      END IF

  ENDSUBROUTINE HDF5_save_CSR_vector

  !**********************************************************************
  ! Save 3D array in HDF5 file format
  !**********************************************************************
  SUBROUTINE HDF5_save_array(Arr, fname)

    IMPLICIT NONE

    REAL, DIMENSION(:, :, :), INTENT(IN) :: Arr
    CHARACTER(LEN=*) :: fname
    CHARACTER(70)  :: npr, nid
    INTEGER :: ierr
    CHARACTER(len=1000) :: fname_complete
    INTEGER(HID_T) :: file_id

    IF (MPIvar%glob_size .GT. 1) THEN
       WRITE (nid, *) MPIvar%glob_id + 1
       WRITE (npr, *) MPIvar%glob_size
       fname_complete = TRIM(ADJUSTL(fname))//'_'//TRIM(ADJUSTL(nid))//'_'//TRIM(ADJUSTL(npr))//'.h5'
    ELSE
       fname_complete = TRIM(ADJUSTL(fname))//'.h5'
    END IF
    CALL HDF5_create(fname_complete, file_id, ierr)
    CALL HDF5_array3D_saving(file_id, Arr, SIZE(Arr, 1), SIZE(Arr, 2), SIZE(Arr, 3), 'array')
    CALL HDF5_close(file_id)
    ! Message to confirm succesful creation and filling of file
    !      IF (MPIvar%glob_id.eq.0) THEN
    !                                                   print*,'Output written to file ', trim(adjustl(fname_complete))
    !                                                   print*,'        '
    !      END IF

  ENDSUBROUTINE HDF5_save_array

  !**********************************************************************
  ! Save 2D array in HDF5 file format
  !**********************************************************************
  SUBROUTINE HDF5_save_matrix(Mat, fname)

    IMPLICIT NONE

    REAL, DIMENSION(:, :), INTENT(IN) :: Mat
    CHARACTER(LEN=*) :: fname
    CHARACTER(70)  :: npr, nid
    INTEGER :: ierr
    CHARACTER(len=1000) :: fname_complete
    INTEGER(HID_T) :: file_id

    IF (MPIvar%glob_size .GT. 1) THEN
       WRITE (nid, *) MPIvar%glob_id + 1
       WRITE (npr, *) MPIvar%glob_size
       fname_complete = TRIM(ADJUSTL(fname))//'_'//TRIM(ADJUSTL(nid))//'_'//TRIM(ADJUSTL(npr))//'.h5'
    ELSE
       fname_complete = TRIM(ADJUSTL(fname))//'.h5'
    END IF
    CALL HDF5_create(fname_complete, file_id, ierr)
    CALL HDF5_array2D_saving(file_id, Mat, SIZE(Mat, 1), SIZE(Mat, 2), 'mat')
    CALL HDF5_close(file_id)
    ! Message to confirm succesful creation and filling of file
    !      IF (MPIvar%glob_id.eq.0) THEN
    !                                                   print*,'Output written to file ', trim(adjustl(fname_complete))
    !                                                   print*,'        '
    !      END IF

  ENDSUBROUTINE HDF5_save_matrix

  !**********************************************************************
  ! Save 1D array in HDF5 file format
  !**********************************************************************
  SUBROUTINE HDF5_save_vector(Vec, fname)

    IMPLICIT NONE

    REAL, DIMENSION(:), INTENT(IN) :: Vec
    CHARACTER(LEN=*) :: fname
    CHARACTER(70)  :: npr, nid
    INTEGER :: ierr
    CHARACTER(len=1000) :: fname_complete
    INTEGER(HID_T) :: file_id

    IF (MPIvar%glob_size .GT. 1) THEN
       WRITE (nid, *) MPIvar%glob_id + 1
       WRITE (npr, *) MPIvar%glob_size
       fname_complete = TRIM(ADJUSTL(fname))//'_'//TRIM(ADJUSTL(nid))//'_'//TRIM(ADJUSTL(npr))//'.h5'
    ELSE
       fname_complete = TRIM(ADJUSTL(fname))//'.h5'
    END IF
    CALL HDF5_create(fname_complete, file_id, ierr)
    CALL HDF5_array1D_saving(file_id, Vec, SIZE(Vec, 1), 'vec')
    CALL HDF5_close(file_id)
    ! Message to confirm succesful creation and filling of file
    !      IF (MPIvar%glob_id.eq.0) THEN
    !                                                   print*,'Output written to file ', trim(adjustl(fname_complete))
    !                                                   print*,'        '
    !      END IF

  ENDSUBROUTINE HDF5_save_vector

  !**********************************************************************
  ! Save 1D array in HDF5 file format
  !**********************************************************************
  SUBROUTINE HDF5_save_vector_int(Vec, fname)

    IMPLICIT NONE

    INTEGER, DIMENSION(:), INTENT(IN) :: Vec
    CHARACTER(LEN=*) :: fname
    CHARACTER(70)  :: npr, nid
    INTEGER :: ierr
    CHARACTER(len=1000) :: fname_complete
    INTEGER(HID_T) :: file_id

    IF (MPIvar%glob_size .GT. 1) THEN
       WRITE (nid, *) MPIvar%glob_id + 1
       WRITE (npr, *) MPIvar%glob_size
       fname_complete = TRIM(ADJUSTL(fname))//'_'//TRIM(ADJUSTL(nid))//'_'//TRIM(ADJUSTL(npr))//'.h5'
    ELSE
       fname_complete = TRIM(ADJUSTL(fname))//'.h5'
    END IF
    CALL HDF5_create(fname_complete, file_id, ierr)
    CALL HDF5_array1D_saving_int(file_id, Vec, SIZE(Vec, 1), 'vec')
    CALL HDF5_close(file_id)
    ! Message to confirm succesful creation and filling of file
    !      IF (MPIvar%glob_id.eq.0) THEN
    !                                                   print*,'Output written to file ', trim(adjustl(fname_complete))
    !                                                   print*,'        '
    !      END IF

  ENDSUBROUTINE HDF5_save_vector_int


  SUBROUTINE copy_file(source_file, destination_file)
    USE iso_fortran_env, ONLY: int64
    CHARACTER(*), INTENT(IN) :: source_file, destination_file
    CHARACTER(1000) :: buffer
    INTEGER(int64) :: bytes_left
    INTEGER :: source_unit, destination_unit, chunk_size

    OPEN(NEWUNIT=source_unit, FILE=source_file, STATUS='old', ACTION='read', ACCESS='stream', FORM='unformatted')
    INQUIRE(FILE=destination_file, NUMBER=destination_unit)
    IF (destination_unit == source_unit) THEN
       CLOSE(source_unit)
       RETURN
    END IF

    OPEN(NEWUNIT=destination_unit, FILE=destination_file, STATUS='replace', ACTION='write', ACCESS='stream', FORM='unformatted')
    INQUIRE(UNIT=source_unit, SIZE=bytes_left)
    DO WHILE (bytes_left > 0)
       chunk_size = INT(MIN(bytes_left, INT(LEN(buffer), int64)))
       READ(source_unit) buffer(:chunk_size)
       WRITE(destination_unit) buffer(:chunk_size)
       bytes_left = bytes_left - chunk_size
    END DO
    CLOSE(source_unit)
    CLOSE(destination_unit)
  ENDSUBROUTINE copy_file

END MODULE in_out

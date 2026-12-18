PROGRAM test_gaussian_sources
  USE globals, ONLY: phys, simpar, input
  USE input_reader, ONLY: read_input
  USE physics, ONLY: initPhys
  USE gaussian_sources, ONLY: Gaussian_profile, prepare_gaussian_sources, add_gaussian_sources
  USE MPI_OMP
  USE in_out, ONLY: save_gaussian_sources
  USE HDF5_io_module, ONLY: HDF5_create, HDF5_close
  USE hdf5, ONLY: HID_T
  IMPLICIT NONE
  INTEGER :: i, ng, ierr, k, planes, trial
  INTEGER(HID_T) :: file
  TYPE(Gaussian_profile), ALLOCATABLE :: profiles(:)
  REAL*8, ALLOCATABLE :: force(:,:), single(:,:), xy(:,:), scale(:)
  CHARACTER(24) :: mode

  CALL get_command_argument(1,mode)
  MPIvar%glob_id = 0
  MPIvar%glob_size = 1
  IF (mode == 'input') THEN
     CALL read_input()
     IF (ALLOCATED(input%gaussian_sources)) ERROR STOP 'unexpected sources'
     WRITE(*,*) 'INACTIVE_PASS'
     STOP
  ENDIF
  CALL init_MPI_OMP()
  CALL read_input()
  CALL initPhys()
  planes = 1
#ifdef TOR3D
  planes = 3
#endif
  OPEN(10,FILE='points.txt',STATUS='old')
  READ(10,*) ng
  ALLOCATE(xy(ng,2),force(ng*planes,phys%neq),single(ng,phys%neq),scale(phys%neq))
  DO i=1,ng
     READ(10,*) xy(i,:)
  END DO
  CLOSE(10)
  xy = xy/simpar%refval_length
  ! Convert local source densities back to SI units per cubic metre.
  scale = simpar%refval_density/simpar%refval_time
  scale(2) = scale(2)*simpar%refval_mass*simpar%refval_speed
#ifdef TEMPERATURE
  scale(3:4) = scale(3:4)*simpar%refval_mass*simpar%refval_speed**2
#endif
#ifdef NEUTRALGAMMA
  scale(phys%idx_gamman_eq) = scale(2)
#endif
  DO trial=1,2
     phys%r_axis = (2.d0+0.1d0*trial)/simpar%refval_length
     phys%z_axis = 0.1d0/simpar%refval_length
     CALL prepare_gaussian_sources(profiles)
     force = 0.d0
     CALL add_gaussian_sources(profiles,xy,force)
     ! A point gets the same density whether sampled alone or as part of an element.
     single = 0.d0
     !$OMP PARALLEL DO
     DO i=1,ng
        CALL add_gaussian_sources(profiles,xy(i:i,:),single(i:i,:))
     END DO
     !$OMP END PARALLEL DO
     IF (ANY(ABS(single-force(:ng,:)) > 1.d-13*ABS(force(:ng,:)))) ERROR STOP 'profile depends on sampling'
     DO k=2,planes
        IF (ANY(force((k-1)*ng+1:k*ng,:) /= force(:ng,:))) ERROR STOP 'toroidal variation'
     END DO
     IF (MPIvar%glob_id == 0) THEN
        DO i=1,ng
           WRITE(*,'(A,*(1X,ES24.16))') 'GAUSSIAN_POINT', force(i,:)*scale
        END DO
     ENDIF
  END DO
  IF (MPIvar%glob_id == 0 .AND. ALLOCATED(input%gaussian_sources)) THEN
     CALL HDF5_create('sources.h5',file)
     CALL save_gaussian_sources(file,input%gaussian_sources)
     CALL HDF5_close(file)
  ENDIF
  CALL MPI_FINALIZE(ierr)
END PROGRAM test_gaussian_sources

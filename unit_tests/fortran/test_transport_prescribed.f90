PROGRAM test_transport_prescribed
  USE globals, ONLY: input, simpar, switch, transport_model_input
  USE MPI_OMP, ONLY: MPIvar
  USE input_reader, ONLY: read_transport_model_input
  USE transport_models_1d, ONLY: transport_model_1d
  USE magnetic_topology, ONLY: magnetic_region_core, magnetic_region_main_sol, magnetic_region_private_flux
  USE HDF5_io_module, ONLY: HID_T, HDF5_create, HDF5_close
  IMPLICIT NONE
  INTEGER(HID_T) :: file_id
  INTEGER :: i, private_flux_addition
  INTEGER, PARAMETER :: regions(5) = [magnetic_region_core, magnetic_region_core, magnetic_region_core, &
       magnetic_region_main_sol, magnetic_region_private_flux]
  REAL*8, PARAMETER :: rho(5) = [0.d0, .125d0, .625d0, 1.2d0, .625d0]
  REAL*8 :: iso(5,5,5), ani(5,5,5), pinch(5,2)
  CHARACTER(LEN=16) :: mode

  CALL get_command_argument(1, mode)
  MPIvar%glob_id = 0
  simpar%refval_time = 2.d0
  simpar%refval_length = 4.d0
  switch%transport_1d = .TRUE.
  input%transport_model_path = 'transport_model.nml'
  CALL read_transport_model_input()
  iso = 10.d0
  ani = 20.d0
  CALL transport_model_1d%load_prescribed(transport_model_input%profile_path, transport_model_input%profile_operation)
  CALL transport_model_1d%set_config(transport_region_policy=transport_model_input%transport_region_policy)
  CALL transport_model_1d%apply_1D_diffusion(rho, iso, ani, regions)
  DO i = 1, 4
     IF (mode == 'replace') THEN
        IF (ANY(iso(i,i,:) /= [i, 2*i, 4*i, 10, 10])) ERROR STOP 'replace or core mask'
        IF (ANY(ani(i,i,:) /= [i, 2*i, 4*i, 20, 20])) ERROR STOP 'anisotropic replace'
     ELSE
        private_flux_addition = MERGE(4*i, 0, mode == 'add_all')
        IF (ANY(iso(i,i,:) /= 10 + [i, 2*i, 4*i, 5*i, private_flux_addition])) ERROR STOP 'add or region mask'
        IF (ANY(ani(i,i,:) /= 20 + [i, 2*i, 4*i, 5*i, private_flux_addition])) ERROR STOP 'anisotropic add'
     ENDIF
  ENDDO
  IF (ANY(iso(5,5,:) /= 10.d0) .OR. ANY(ani(1,2,:) /= 20.d0)) ERROR STOP 'unrelated entries changed'
  CALL transport_model_1d%compute_1D_pinch_matrix([0.d0,1.d0],.5d0,pinch,magnetic_region_core,[1.d0,0.d0])
  IF (ANY(pinch /= 0.d0)) ERROR STOP 'unexpected pinch'
  CALL HDF5_create('output.h5', file_id)
  CALL transport_model_1d%write_hdf5(file_id)
  CALL HDF5_close(file_id)
END PROGRAM test_transport_prescribed

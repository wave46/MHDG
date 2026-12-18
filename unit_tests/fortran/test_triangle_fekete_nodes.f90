PROGRAM test_triangle_fekete_nodes
  USE iso_fortran_env, ONLY: int64
  USE HDF5, ONLY: HID_T
  USE HDF5_io_module, ONLY: HDF5_open, HDF5_create, HDF5_close, HDF5_array2D_reading, HDF5_array2D_saving
  USE prec_const, ONLY: float
  USE reference_element, ONLY: read_fekete_nodes_2D
  USE types, ONLY: Reference_element_type
  IMPLICIT NONE

  TYPE(Reference_element_type) :: refEl
  INTEGER(HID_T) :: file_id
  CHARACTER(*), PARAMETER :: override_name = 'positionFeketeNodesTri2D.h5'
  INTEGER :: degree, count, ierr, unit
  CHARACTER(3) :: dataset
  CHARACTER(4096) :: path
  REAL(float), ALLOCATABLE :: expected(:, :)
  LOGICAL :: exists

  INQUIRE(FILE=override_name, EXIST=exists)
  IF (exists) ERROR STOP 'The embedded-node check must run without a table in its working directory'
  CALL GET_COMMAND_ARGUMENT(1, path)
  CALL HDF5_open(TRIM(path), file_id, ierr)
  IF (ierr /= 0) ERROR STOP 'Cannot open the exported Fekete table for comparison'

  DO degree = 3, 20
     count = (degree + 1)*(degree + 2)/2
     ALLOCATE(refEl%coord2d(count, 2), expected(count, 2))
     refEl%Ndeg = degree
     CALL read_fekete_nodes_2D(refEl)

     WRITE (dataset, '(A,I0)') 'P', degree
     CALL HDF5_array2D_reading(file_id, expected, dataset, ierr)
     IF (ierr /= 0) ERROR STOP 'Cannot read the exported Fekete nodes'
     IF (ANY(TRANSFER(refEl%coord2d, [0_int64]) /= TRANSFER(expected, [0_int64]))) THEN
        WRITE (*,'(A)') 'Embedded Fekete nodes differ from the exported coordinates for ' // TRIM(dataset)
        STOP 1
     ENDIF
     DEALLOCATE(refEl%coord2d, expected)
  ENDDO
  PRINT *, 'Embedded triangular Fekete nodes match the exported table for P3 through P20'

  ! Distinguish the override from the generated values by moving one interior node.
  count = 45
  ALLOCATE(refEl%coord2d(count, 2), expected(count, 2))
  refEl%Ndeg = 8
  CALL HDF5_array2D_reading(file_id, expected, 'P8', ierr)
  IF (ierr /= 0) ERROR STOP 'Cannot read the exported P8 Fekete nodes'
  CALL HDF5_close(file_id)
  expected(count, 1) = expected(count, 1) + 1.e-4_float
  CALL HDF5_create(override_name, file_id, ierr)
  IF (ierr /= 0) ERROR STOP 'Cannot create the test table override'
  CALL HDF5_array2D_saving(file_id, expected, count, 2, 'P8')
  CALL HDF5_close(file_id)
  CALL read_fekete_nodes_2D(refEl)

  OPEN(NEWUNIT=unit, FILE=override_name, STATUS='old', ACCESS='stream', FORM='unformatted')
  CLOSE(unit, STATUS='delete')
  IF (ANY(refEl%coord2d /= expected)) ERROR STOP 'The run-directory P8 Fekete override was ignored'
  PRINT *, 'The run-directory P8 Fekete table takes precedence'
END PROGRAM test_triangle_fekete_nodes

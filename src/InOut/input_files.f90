MODULE input_files
  IMPLICIT NONE
  PRIVATE
  PUBLIC :: resolve_input_filename, numbered_stem, numbered_filename, last_numbered_frame
  PUBLIC :: set_mesh_order_suffix
CONTAINS
  SUBROUTINE set_mesh_order_suffix(name, degree)
    CHARACTER(*), INTENT(INOUT) :: name
    INTEGER, INTENT(IN) :: degree
    CHARACTER(16) :: number
    INTEGER :: marker, last, digits

    ! Only a trailing _P<degree> in the mesh stem identifies its order.
    marker = INDEX(name, '_P', BACK=.TRUE.)
    IF (marker <= INDEX(name, '/', BACK=.TRUE.)) RETURN
    last = LEN_TRIM(name)
    IF (last >= 3) THEN
       IF (name(last-2:last) == '.h5') last = last-3
    ENDIF
    digits = marker+2
    IF (digits > last) RETURN
    IF (VERIFY(name(digits:last),'0123456789') /= 0) RETURN
    WRITE(number,'(I0)') degree
    name = name(:digits-1)//TRIM(number)//name(last+1:)
  END SUBROUTINE set_mesh_order_suffix

  SUBROUTINE resolve_input_filename(path, extension, filename, ierr)
    CHARACTER(LEN=*), INTENT(IN) :: path, extension
    CHARACTER(LEN=*), INTENT(OUT) :: filename
    INTEGER, INTENT(OUT) :: ierr
    INTEGER :: n, ext_length
    LOGICAL :: exists

    ierr = -1
    filename = TRIM(ADJUSTL(path))
    n = LEN_TRIM(filename)
    IF (n == 0) RETURN
    INQUIRE(FILE=TRIM(filename), EXIST=exists)
    IF (exists) THEN
       ierr = 0
       RETURN
    ENDIF
    ext_length = LEN_TRIM(extension)
    IF (ext_length == 0) RETURN
    IF (n >= ext_length) THEN
       IF (filename(n-ext_length+1:n) == TRIM(extension)) RETURN
    ENDIF
    filename = TRIM(ADJUSTL(path))//TRIM(extension)
    INQUIRE(FILE=TRIM(filename), EXIST=exists)
    IF (exists) ierr = 0
  END SUBROUTINE resolve_input_filename
  SUBROUTINE numbered_stem(path, stem, ierr, message)
    CHARACTER(LEN=*), INTENT(IN) :: path
    CHARACTER(LEN=*), INTENT(OUT) :: stem, message
    INTEGER, INTENT(OUT) :: ierr
    INTEGER :: n

    stem = TRIM(ADJUSTL(path))
    n = LEN_TRIM(stem)
    ierr = -1
    message = 'Numbered input requires a stem or an initial _0000.h5 filename: '//TRIM(path)
    IF (n == 0) RETURN
    IF (n >= 3) THEN
       IF (stem(n-2:n) == '.h5') THEN
          IF (n <= 8) RETURN
          IF (stem(n-7:n) /= '_0000.h5') RETURN
          stem = stem(:n-8)
       ENDIF
    ENDIF
    ierr = 0
    message = ''
  END SUBROUTINE numbered_stem

  FUNCTION numbered_filename(stem, frame) RESULT(filename)
    CHARACTER(LEN=*), INTENT(IN) :: stem
    INTEGER, INTENT(IN) :: frame
    CHARACTER(LEN=1000) :: filename
    CHARACTER(LEN=4) :: index
    WRITE(index, '(I4.4)') frame
    filename = TRIM(stem)//'_'//index//'.h5'
  END FUNCTION numbered_filename

  INTEGER FUNCTION last_numbered_frame(filename) RESULT(last_frame)
    CHARACTER(LEN=*), INTENT(IN) :: filename
    CHARACTER(LEN=1000) :: stem, message
    INTEGER :: n, frame, ierr
    LOGICAL :: exists

    last_frame = 0
    n = LEN_TRIM(filename)
    IF (n <= 8) RETURN
    IF (filename(n-7:n) /= '_0000.h5') RETURN
    CALL numbered_stem(filename, stem, ierr, message)
    IF (ierr /= 0) RETURN
    DO frame = 1, 9999
       INQUIRE(FILE=numbered_filename(stem, frame), EXIST=exists)
       IF (.NOT. exists) EXIT
       last_frame = frame
    ENDDO
  END FUNCTION last_numbered_frame
END MODULE input_files

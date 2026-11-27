MODULE adaptivity_mesher_module
  USE iso_c_binding, ONLY: c_size_t
  USE gmsh, ONLY: gmsh_t
  USE solver_status, ONLY: solver_status_t,solve_retry,solve_success
  IMPLICIT NONE
  PRIVATE
  PUBLIC :: generate_candidate
CONTAINS
  SUBROUTINE generate_candidate(gm,order,limit,aligned,status)
    TYPE(gmsh_t), INTENT(IN) :: gm
    INTEGER, INTENT(IN) :: order,limit
    LOGICAL, INTENT(IN) :: aligned
    TYPE(solver_status_t), INTENT(OUT) :: status
    status = solver_status_t()
    IF (aligned) CALL gm%option%setNumber('Mesh.ElementOrder',1.d0)
    CALL gm%model%mesh%generate(2)
    CALL check_cell_limit(gm,limit,status)
    IF (status%outcome/=solve_success) RETURN
    CALL gm%model%mesh%setOrder(order)
    CALL gm%model%mesh%optimize('HighOrder')
  END SUBROUTINE generate_candidate

  SUBROUTINE check_cell_limit(gm,limit,status)
    TYPE(gmsh_t), INTENT(IN) :: gm
    INTEGER, INTENT(IN) :: limit
    TYPE(solver_status_t), INTENT(INOUT) :: status
    INTEGER, ALLOCATABLE :: types(:)
    INTEGER(c_size_t), ALLOCATABLE :: tags(:),nodes(:)
    INTEGER :: i,count
    IF (limit==0) RETURN
    CALL gm%model%mesh%getElementTypes(types,dim=2)
    count = 0
    DO i=1,SIZE(types)
       CALL gm%model%mesh%getElementsByType(types(i),tags,nodes)
       count = count+SIZE(tags)
    ENDDO
    IF (count<=limit) RETURN
    status%outcome = solve_retry
    WRITE(status%message,'(A,I0,A,I0)') 'Adaptive mesh exceeds max_elements: candidate=',count,', limit=',limit
  END SUBROUTINE check_cell_limit

END MODULE adaptivity_mesher_module

! Every movable corner in a patch moves along the same normal. The determinant
! is then affine in the signed displacements. Minimize their largest magnitude.
MODULE field_repair_motion
  USE globals, ONLY: refElPol
  USE field_repair_geometry, ONLY: triangle_basis, edge_lengths, cross, map_nodes, determinant_coefficients
  USE field_repair_topology, ONLY: candidate_mesh
  IMPLICIT NONE
  PRIVATE
  PUBLIC :: widen_patch

  INTEGER, PARAMETER :: next_corner(3) = [2,3,1], previous_corner(3) = [3,1,2]
  REAL*8, PARAMETER :: corner_xi(3) = [-1.d0,1.d0,0.d0], corner_eta(3) = [-1.d0,0.d0,1.d0]
  REAL*8, PARAMETER :: pivot_tolerance = 1.d-10

  TYPE motion_constraints
     REAL*8, ALLOCATABLE :: matrix(:,:), upper(:)
     INTEGER :: row_count = 0, first_cell_row
   CONTAINS
     PROCEDURE :: append_row
     PROCEDURE :: require_height
     PROCEDURE :: solve => solve_bounded_motion
  END TYPE

  TYPE simplex_tableau
     REAL*8, ALLOCATABLE :: values(:,:)
     INTEGER, ALLOCATABLE :: basic(:), nonbasic(:)
   CONTAINS
     PROCEDURE :: optimize
     PROCEDURE :: entering_column
     PROCEDURE :: leaving_row
     PROCEDURE :: pivot
  END TYPE
CONTAINS
  SUBROUTINE widen_patch(mesh,basis,cells,failing,free_vertices,worst_cell,target,feasible)
    TYPE(candidate_mesh), INTENT(INOUT) :: mesh
    TYPE(triangle_basis), INTENT(IN) :: basis
    INTEGER, INTENT(IN) :: cells(:), free_vertices(:), worst_cell
    LOGICAL, INTENT(IN) :: failing(:)
    REAL*8, INTENT(IN) :: target
    LOGICAL, INTENT(OUT) :: feasible
    TYPE(motion_constraints) :: constraints
    INTEGER, ALLOCATABLE :: variable_for_vertex(:)
    REAL*8 :: normal(2), caps(SIZE(free_vertices)), shifts(SIZE(free_vertices))
    INTEGER :: variable, cell, member, capacity, variables

    feasible = .TRUE.
    variables = SIZE(free_vertices)
    IF (variables == 0) RETURN ! A boundary-only patch proceeds directly to bisection.
    normal = longest_edge_normal(mesh%xy(:,:,worst_cell))
    ALLOCATE(variable_for_vertex(MAXVAL(mesh%vertex)),source=0)
    DO variable = 1,variables
       variable_for_vertex(free_vertices(variable)) = variable
    ENDDO
    capacity = MAX(16,8*SIZE(cells)+3*variables)
    ALLOCATE(constraints%matrix(capacity,variables+1),constraints%upper(capacity))
    caps = HUGE(1.d0)
    DO member = 1,SIZE(cells)
       cell = cells(member)
       CALL constrain_triangle(constraints,basis,mesh%xy(:,:,cell),variable_for_vertex(mesh%vertex(:,cell)), &
            normal,target,failing(cell),caps,feasible)
       IF (.NOT.feasible) RETURN
    ENDDO
    CALL constraints%solve(caps,target,shifts,feasible)
    IF (feasible) CALL displace_vertices(mesh,basis,cells,variable_for_vertex,normal,shifts)
  END SUBROUTINE

  FUNCTION longest_edge_normal(points) RESULT(normal)
    REAL*8, INTENT(IN) :: points(:,:)
    REAL*8 :: lengths(3), tangent(2), normal(2)
    INTEGER :: edge
    lengths = edge_lengths(points)
    edge = MAXLOC(lengths,DIM=1)
    tangent = (points(next_corner(edge),:) - points(edge,:))/lengths(edge)
    normal = [-tangent(2),tangent(1)]
  END FUNCTION

  SUBROUTINE constrain_triangle(constraints,basis,points,variables,normal,target,failing,caps,feasible)
    TYPE(motion_constraints), INTENT(INOUT) :: constraints
    TYPE(triangle_basis), INTENT(IN) :: basis
    REAL*8, INTENT(IN) :: points(:,:), normal(2), target
    INTEGER, INTENT(IN) :: variables(3)
    LOGICAL, INTENT(IN) :: failing
    REAL*8, INTENT(INOUT) :: caps(:)
    LOGICAL, INTENT(OUT) :: feasible
    REAL*8 :: relative(SIZE(points,1),2), solver_nodes(SIZE(points,1),2), lengths(3), longest
    REAL*8 :: tangent_xi(2), tangent_eta(2)
    INTEGER :: corner, variable, gauss

    relative = points - SPREAD(points(1,:),1,SIZE(points,1))
    lengths = edge_lengths(relative)
    longest = MAXVAL(lengths)
    DO corner = 1,3
       variable = variables(corner)
       IF (variable == 0) CYCLE
       caps(variable) = MIN(caps(variable),MIN(lengths(corner),lengths(previous_corner(corner)))/4)
    ENDDO
    constraints%first_cell_row = constraints%row_count + 1
    solver_nodes = MATMUL(basis%to_solver,relative)
    DO gauss = 1,SIZE(refElPol%Nxi2D,1)
       tangent_xi = 2*MATMUL(refElPol%Nxi2D(gauss,:),solver_nodes)
       tangent_eta = 2*MATMUL(refElPol%Neta2D(gauss,:),solver_nodes)
       CALL constrain_height(constraints,tangent_xi,tangent_eta,longest,normal,variables,target,failing)
    ENDDO
    CALL constrain_height(constraints,relative(2,:)-relative(1,:),relative(3,:)-relative(1,:), &
         longest,normal,variables,target,.FALSE.)
    CALL protect_curved_edges(constraints,basis,relative,corner_xi,corner_eta,longest,normal,variables,target,0,feasible)
  END SUBROUTINE

  SUBROUTINE constrain_height(constraints,tangent_xi,tangent_eta,length,normal,variables,target,require_full_opening)
    TYPE(motion_constraints), INTENT(INOUT) :: constraints
    REAL*8, INTENT(IN) :: tangent_xi(2), tangent_eta(2), length, normal(2), target
    INTEGER, INTENT(IN) :: variables(3)
    LOGICAL, INTENT(IN) :: require_full_opening
    REAL*8 :: height, slopes(3), minimum
    height = cross(tangent_xi,tangent_eta)/length
    slopes = (corner_xi*cross(normal,tangent_eta)+corner_eta*cross(tangent_xi,normal))/length
    minimum = MIN(target,MAX(.8d0*height,.5d0*target))
    IF (require_full_opening) minimum = target
    CALL constraints%require_height(variables,slopes,(height-minimum)/target)
  END SUBROUTINE

  ! Positive Bernstein coefficients bound the entire curved triangle. A mixed
  ! coefficient hull can still represent a positive map; check its four quarters.
  RECURSIVE SUBROUTINE protect_curved_edges(constraints,basis,points,corner_dr,corner_ds,length,normal,variables, &
       target,depth,feasible)
    TYPE(motion_constraints), INTENT(INOUT) :: constraints
    TYPE(triangle_basis), INTENT(IN) :: basis
    REAL*8, INTENT(IN) :: points(:,:), corner_dr(3), corner_ds(3), length, normal(2), target
    INTEGER, INTENT(IN) :: variables(3), depth
    LOGICAL, INTENT(OUT) :: feasible
    REAL*8 :: child_dr(3), child_ds(3), values(basis%p*(2*basis%p-1)), gradients(3,SIZE(values)), minimum
    INTEGER :: coefficient, child

    CALL determinant_coefficients(basis,points,length,values,normal,corner_dr,corner_ds,gradients)
    feasible = MINVAL(values) > 0
    IF (feasible) THEN
       DO coefficient = 1,SIZE(values)
          minimum = MIN(target*.5d0,.75d0*values(coefficient))
          CALL constraints%require_height(variables,gradients(:,coefficient),(values(coefficient)-minimum)/target)
       ENDDO
       RETURN
    ENDIF
    IF (depth == 7) RETURN
    DO child = 1,4
       child_dr = .5d0*corner_dr
       child_ds = .5d0*corner_ds
       IF (child == 4) THEN ! The central reference child has rotated axes.
          child_dr = .5d0*corner_ds
          child_ds = .5d0*(corner_ds-corner_dr)
       ENDIF
       CALL protect_curved_edges(constraints,basis,map_nodes(basis%quarter(:,:,child),points),child_dr,child_ds, &
            length*.25d0,normal,variables,target,depth+1,feasible)
       IF (.NOT.feasible) RETURN
    ENDDO
  END SUBROUTINE

  SUBROUTINE require_height(this,variables,gradient,upper)
    CLASS(motion_constraints), INTENT(INOUT) :: this
    INTEGER, INTENT(IN) :: variables(3)
    REAL*8, INTENT(IN) :: gradient(3), upper
    REAL*8 :: coefficients(SIZE(this%matrix,2)-1)
    INTEGER :: corner, row
    coefficients = 0
    DO corner = 1,3
       IF (variables(corner) /= 0) coefficients(variables(corner)) = -gradient(corner)
    ENDDO
    ! Affine cells can give identical slopes at many quadrature points.
    DO row = this%first_cell_row,this%row_count
       IF (MAXVAL(ABS(this%matrix(row,:SIZE(coefficients))-coefficients)) > 1.d-10) CYCLE
       this%upper(row) = MIN(this%upper(row),upper)
       RETURN
    ENDDO
    CALL this%append_row(upper)
    this%matrix(this%row_count,:SIZE(coefficients)) = coefficients
  END SUBROUTINE

  SUBROUTINE append_row(this,upper)
    CLASS(motion_constraints), INTENT(INOUT) :: this
    REAL*8, INTENT(IN) :: upper
    REAL*8, ALLOCATABLE :: larger_matrix(:,:), larger_upper(:)
    INTEGER :: rows
    rows = this%row_count
    IF (rows == SIZE(this%upper)) THEN
       ALLOCATE(larger_matrix(2*rows,SIZE(this%matrix,2)),larger_upper(2*rows))
       larger_matrix(:rows,:) = this%matrix
       larger_upper(:rows) = this%upper
       CALL MOVE_ALLOC(larger_matrix,this%matrix)
       CALL MOVE_ALLOC(larger_upper,this%upper)
    ENDIF
    this%row_count = rows+1
    this%matrix(rows+1,:) = 0
    this%upper(rows+1) = upper
  END SUBROUTINE

  SUBROUTINE solve_bounded_motion(this,caps,target,shifts,feasible)
    CLASS(motion_constraints), INTENT(INOUT) :: this
    REAL*8, INTENT(IN) :: caps(:), target
    REAL*8, INTENT(OUT) :: shifts(:)
    LOGICAL, INTENT(OUT) :: feasible
    REAL*8 :: scaled_caps(SIZE(caps))
    INTEGER :: variable, objective, rows

    ! y=(displacement+cap)/target is nonnegative. The last variable bounds
    ! both signs of every displacement and is the objective to minimize.
    scaled_caps = caps/target
    rows = this%row_count
    objective = SIZE(caps)+1
    this%upper(:rows) = this%upper(:rows)+MATMUL(this%matrix(:rows,:SIZE(caps)),scaled_caps)
    DO variable = 1,SIZE(caps)
       CALL this%append_row(2*scaled_caps(variable))
       this%matrix(this%row_count,variable) = 1
       CALL this%append_row(scaled_caps(variable))
       this%matrix(this%row_count,[variable,objective]) = [1,-1]
       CALL this%append_row(-scaled_caps(variable))
       this%matrix(this%row_count,[variable,objective]) = [-1,-1]
    ENDDO
    rows = this%row_count
    CALL least_motion(this%matrix(:rows,:),this%upper(:rows),shifts,feasible)
    IF (feasible) shifts = (shifts-scaled_caps)*target
  END SUBROUTINE

  SUBROUTINE displace_vertices(mesh,basis,cells,variable_for_vertex,normal,shifts)
    TYPE(candidate_mesh), INTENT(INOUT) :: mesh
    TYPE(triangle_basis), INTENT(IN) :: basis
    INTEGER, INTENT(IN) :: cells(:), variable_for_vertex(:)
    REAL*8, INTENT(IN) :: normal(2), shifts(:)
    REAL*8 :: corner_shift(3), nodal_shift(SIZE(basis%bary,1))
    INTEGER :: member, cell, corner, variable, axis
    DO member = 1,SIZE(cells)
       cell = cells(member)
       corner_shift = 0
       DO corner = 1,3
          variable = variable_for_vertex(mesh%vertex(corner,cell))
          IF (variable /= 0) corner_shift(corner) = shifts(variable)
       ENDDO
       nodal_shift = MATMUL(basis%bary(:,[3,1,2]),corner_shift)
       DO axis = 1,2
          mesh%xy(:,axis,cell) = mesh%xy(:,axis,cell) + normal(axis)*nodal_shift
       ENDDO
       mesh%changed(cell) = .TRUE.
       mesh%error(cell) = -1
    ENDDO
  END SUBROUTINE

  ! Two-phase primal simplex for matrix*x <= upper and x >= 0.
  SUBROUTINE least_motion(matrix,upper,solution,feasible)
    REAL*8, INTENT(IN) :: matrix(:,:), upper(:)
    REAL*8, INTENT(OUT) :: solution(:)
    LOGICAL, INTENT(OUT) :: feasible
    TYPE(simplex_tableau) :: tableau
    INTEGER :: rows, columns, artificial, rhs, row, column, index

    rows = SIZE(matrix,1)
    columns = SIZE(matrix,2)
    artificial = columns+1
    rhs = columns+2
    ALLOCATE(tableau%values(rows+2,rhs),source=0.d0)
    tableau%values(:rows,:columns) = matrix
    tableau%values(:rows,artificial) = -1
    tableau%values(:rows,rhs) = upper
    tableau%values(rows+1,columns) = 1
    tableau%values(rows+2,artificial) = 1
    tableau%basic = [(columns+index,index=1,rows)]
    tableau%nonbasic = [(index,index=1,columns),-1]

    feasible = .FALSE.
    row = MINLOC(upper,DIM=1)
    IF (upper(row) < -pivot_tolerance) CALL tableau%pivot(row,artificial)
    IF (.NOT.tableau%optimize(rows+2,allow_artificial=.TRUE.)) RETURN
    IF (ABS(tableau%values(rows+2,rhs)) > 100*pivot_tolerance) RETURN
    row = FINDLOC(tableau%basic,-1,DIM=1)
    IF (row /= 0) THEN
       column = MAXLOC(ABS(tableau%values(row,:artificial)),DIM=1)
       IF (ABS(tableau%values(row,column)) > pivot_tolerance) CALL tableau%pivot(row,column)
    ENDIF

    IF (.NOT.tableau%optimize(rows+1,allow_artificial=.FALSE.)) RETURN
    solution = 0
    DO row = 1,rows
       index = tableau%basic(row)
       IF (index >= 1 .AND. index <= SIZE(solution)) solution(index) = tableau%values(row,rhs)
    ENDDO
    feasible = .TRUE.
  END SUBROUTINE

  LOGICAL FUNCTION optimize(this,objective,allow_artificial) RESULT(converged)
    CLASS(simplex_tableau), INTENT(INOUT) :: this
    INTEGER, INTENT(IN) :: objective
    LOGICAL, INTENT(IN) :: allow_artificial
    INTEGER :: iteration, column, row
    converged = .FALSE.
    DO iteration = 1,10000
       column = this%entering_column(objective,allow_artificial)
       IF (column == 0) THEN
          converged = .TRUE.
          RETURN
       ENDIF
       row = this%leaving_row(column)
       IF (row == 0) RETURN
       CALL this%pivot(row,column)
    ENDDO
  END FUNCTION

  INTEGER FUNCTION entering_column(this,objective,allow_artificial) RESULT(selected)
    CLASS(simplex_tableau), INTENT(IN) :: this
    INTEGER, INTENT(IN) :: objective
    LOGICAL, INTENT(IN) :: allow_artificial
    INTEGER :: column
    selected = 0
    DO column = 1,SIZE(this%nonbasic)
       IF (.NOT.allow_artificial .AND. this%nonbasic(column) == -1) CYCLE
       IF (this%values(objective,column) >= -pivot_tolerance) CYCLE
       IF (selected /= 0) THEN
          IF (this%nonbasic(column) >= this%nonbasic(selected)) CYCLE
       ENDIF
       selected = column
    ENDDO
  END FUNCTION

  INTEGER FUNCTION leaving_row(this,column) RESULT(selected)
    CLASS(simplex_tableau), INTENT(IN) :: this
    INTEGER, INTENT(IN) :: column
    INTEGER :: row, rhs
    REAL*8 :: ratio, best
    rhs = SIZE(this%values,2)
    best = HUGE(1.d0)
    selected = 0
    DO row = 1,SIZE(this%basic)
       IF (this%values(row,column) <= pivot_tolerance) CYCLE
       ratio = this%values(row,rhs)/this%values(row,column)
       IF (ratio > best+pivot_tolerance) CYCLE
       IF (selected /= 0) THEN
          IF (ratio >= best-pivot_tolerance .AND. this%basic(row) > this%basic(selected)) CYCLE
       ENDIF
       selected = row
       best = ratio
    ENDDO
  END FUNCTION

  SUBROUTINE pivot(this,row,column)
    CLASS(simplex_tableau), INTENT(INOUT) :: this
    INTEGER, INTENT(IN) :: row, column
    INTEGER :: other, old_basic
    REAL*8 :: inverse_pivot, multiplier
    inverse_pivot = 1.d0/this%values(row,column)
    DO other = 1,SIZE(this%values,1)
       IF (other == row) CYCLE
       multiplier = this%values(other,column)*inverse_pivot
       this%values(other,:) = this%values(other,:)-multiplier*this%values(row,:)
       this%values(other,column) = -multiplier
    ENDDO
    this%values(row,:) = this%values(row,:)*inverse_pivot
    this%values(row,column) = inverse_pivot
    old_basic = this%basic(row)
    this%basic(row) = this%nonbasic(column)
    this%nonbasic(column) = old_basic
  END SUBROUTINE
END MODULE

! Geometry of a complete high-order triangle on Gmsh or solver nodes.
MODULE field_repair_geometry
  USE reference_element, ONLY: bernstein_basis
  USE adaptivity_mesher_module, ONLY: gmsh_bernstein_transform, triangle_control_differences, bernstein_index
  USE globals, ONLY: refElPol
  USE LinearAlgebra, ONLY: invert_matrix
  IMPLICIT NONE
  PRIVATE
  PUBLIC :: triangle_basis, init_basis, child_map, map_nodes, certified, determinant_coefficients, cross, edge_lengths

  TYPE triangle_basis
     INTEGER :: p
     REAL*8, ALLOCATABLE :: bary(:,:), inverse(:,:), to_solver(:,:), quarter(:,:,:)
  END TYPE

  ! Three reference corners followed by the midpoints of sides 12, 23 and 31.
  REAL*8, PARAMETER :: reference_nodes(2,6) = RESHAPE([0.d0,0.d0, 1.d0,0.d0, 0.d0,1.d0, &
       .5d0,0.d0, .5d0,.5d0, 0.d0,.5d0],[2,6])
  INTEGER, PARAMETER :: quarter_corners(3,4) = RESHAPE([1,4,6, 4,2,5, 6,5,3, 4,5,6],[3,4])
CONTAINS
  SUBROUTINE init_basis(basis,degree,solver_nodes)
    TYPE(triangle_basis), INTENT(OUT) :: basis
    INTEGER, INTENT(IN) :: degree
    LOGICAL, OPTIONAL, INTENT(IN) :: solver_nodes
    LOGICAL :: native
    REAL*8, ALLOCATABLE :: solver_points(:,:)
    INTEGER :: node_count, node, child

    basis%p = degree
    node_count = (degree+1)*(degree+2)/2
    ALLOCATE(basis%bary(node_count,3))
    ALLOCATE(basis%inverse(node_count,node_count),solver_points(node_count,3),basis%quarter(node_count,node_count,4))
    solver_points(:,1:2) = (refElPol%coord2d+1.d0)/2
    solver_points(:,3) = 1.d0-SUM(solver_points(:,:2),DIM=2)
    native = .FALSE.
    IF (PRESENT(solver_nodes)) native = solver_nodes
    IF (native) THEN
       basis%bary = solver_points
       CALL invert_matrix(bernstein_basis(solver_points,degree),basis%inverse)
       ALLOCATE(basis%to_solver(node_count,node_count),source=0.d0)
       DO node = 1,node_count
          basis%to_solver(node,node) = 1.d0
       ENDDO
    ELSE
       CALL gmsh_bernstein_transform(degree,basis%inverse,basis%bary)
       basis%to_solver = MATMUL(bernstein_basis(solver_points,degree),basis%inverse)
    ENDIF
    DO child = 1,4
       basis%quarter(:,:,child) = child_map(basis,quarter_corners(:,child))
    ENDDO
  END SUBROUTINE

  FUNCTION child_map(basis,corners) RESULT(weights)
    TYPE(triangle_basis), INTENT(IN) :: basis
    INTEGER, INTENT(IN) :: corners(3)
    REAL*8 :: weights(SIZE(basis%bary,1),SIZE(basis%bary,1)), points(SIZE(basis%bary,1),3)
    points(:,1:2) = MATMUL(basis%bary(:,[3,1,2]),TRANSPOSE(reference_nodes(:,corners)))
    points(:,3) = 1.d0-SUM(points(:,1:2),DIM=2)
    weights = MATMUL(bernstein_basis(points,basis%p),basis%inverse)
  END FUNCTION

  PURE FUNCTION map_nodes(weights,points) RESULT(mapped)
    REAL*8, INTENT(IN) :: weights(:,:), points(:,:)
    REAL*8 :: mapped(SIZE(weights,1),2)
    mapped = SPREAD(points(1,:),1,SIZE(mapped,1)) + MATMUL(weights,points-SPREAD(points(1,:),1,SIZE(points,1)))
  END FUNCTION

  PURE REAL*8 FUNCTION cross(first,second)
    REAL*8, INTENT(IN) :: first(2), second(2)
    cross = first(1)*second(2)-first(2)*second(1)
  END FUNCTION

  PURE FUNCTION edge_lengths(points) RESULT(lengths)
    REAL*8, INTENT(IN) :: points(:,:)
    REAL*8 :: lengths(3)
    lengths = NORM2(points([2,3,1],:)-points(1:3,:),DIM=2)
  END FUNCTION

  RECURSIVE LOGICAL FUNCTION certified(basis,points,depth) RESULT(positive)
    TYPE(triangle_basis), INTENT(IN) :: basis
    REAL*8, INTENT(IN) :: points(:,:)
    INTEGER, INTENT(IN) :: depth
    REAL*8 :: coefficients(basis%p*(2*basis%p-1)), extent
    INTEGER :: child
    CALL determinant_coefficients(basis,points,1.d0,coefficients)
    extent = MAXVAL(ABS(points-SPREAD(points(1,:),1,SIZE(points,1))))
    positive = MINVAL(coefficients) > 1.d-11*extent**2
    IF (positive .OR. depth == 7) RETURN
    DO child = 1,4
       IF (.NOT.certified(basis,map_nodes(basis%quarter(:,:,child),points),depth+1)) RETURN
    ENDDO
    positive = .TRUE.
  END FUNCTION

  ! Pair the two degree-(p-1) derivative polynomials to bound the degree-(2p-2)
  ! determinant everywhere. With parallel corner motion its change is linear.
  SUBROUTINE determinant_coefficients(basis,points,length,values,normal,corner_dr,corner_ds,gradients)
    TYPE(triangle_basis), INTENT(IN) :: basis
    REAL*8, INTENT(IN) :: points(:,:), length
    REAL*8, INTENT(OUT) :: values(:)
    REAL*8, OPTIONAL, INTENT(IN) :: normal(2), corner_dr(3), corner_ds(3)
    REAL*8, OPTIONAL, INTENT(OUT) :: gradients(:,:)
    INTEGER :: degree, terms, first, second, result_term, powers(2,basis%p*(basis%p+1)/2)
    REAL*8 :: tangent_r(2,SIZE(powers,2)), tangent_s(2,SIZE(powers,2)), weight, factor(SIZE(powers,2))
    REAL*8 :: reciprocal_factor(SIZE(values))

    degree = basis%p-1
    terms = SIZE(powers,2)
    CALL triangle_control_differences(basis%p,basis%inverse,points-SPREAD(points(1,:),1,SIZE(points,1)), &
         tangent_r,tangent_s,powers)
    tangent_r = basis%p*tangent_r
    tangent_s = basis%p*tangent_s
    CALL product_factors(degree,factor,reciprocal_factor)
    values = 0
    IF (PRESENT(gradients)) gradients = 0
    DO first = 1,terms
       DO second = 1,terms
          result_term = bernstein_index(2*degree,powers(1,first)+powers(1,second),powers(2,first)+powers(2,second))
          weight = factor(first)*factor(second)*reciprocal_factor(result_term)/length
          values(result_term) = values(result_term) + weight*cross(tangent_r(:,first),tangent_s(:,second))
          IF (PRESENT(gradients)) gradients(:,result_term) = gradients(:,result_term) + weight * &
               (corner_dr*cross(normal,tangent_s(:,second)) + corner_ds*cross(tangent_r(:,first),normal))
       ENDDO
    ENDDO
  END SUBROUTINE

  SUBROUTINE product_factors(degree,factor,reciprocal_factor)
    INTEGER, INTENT(IN) :: degree
    REAL*8, INTENT(OUT) :: factor(:), reciprocal_factor(:)
    REAL*8 :: factorial(0:2*degree)
    INTEGER :: power_r, power_s, index
    factorial(0) = 1
    DO index = 1,2*degree
       factorial(index) = index*factorial(index-1)
    ENDDO
    DO power_r = 0,2*degree
       DO power_s = 0,2*degree-power_r
          index = bernstein_index(2*degree,power_r,power_s)
          reciprocal_factor(index) = factorial(power_r)*factorial(power_s)*factorial(2*degree-power_r-power_s)/factorial(2*degree)
          IF (power_r+power_s > degree) CYCLE
          index = bernstein_index(degree,power_r,power_s)
          factor(index) = factorial(degree)/(factorial(power_r)*factorial(power_s)*factorial(degree-power_r-power_s))
       ENDDO
    ENDDO
  END SUBROUTINE

END MODULE

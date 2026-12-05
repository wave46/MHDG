!************************************************************
! project: MHDG
! file: inout.f90
! date: 06/09/2016
! Module for schock capturing adaptivity
!************************************************************

MODULE adaptivity_estimator_module
  USE globals
  USE reference_element
  USE gmsh
  USE adaptivity_common_module
  USE MPI_OMP
  IMPLICIT NONE

CONTAINS

   SUBROUTINE apply_estimator(h_map_elements, order, h_target_elements)
      REAL*8, INTENT(IN)  :: h_map_elements(:)
      INTEGER, INTENT(IN) :: order
      REAL*8, INTENT(OUT) :: h_target_elements(:)
      REAL*8 :: factor(SIZE(h_map_elements))
      CALL estimator_size_factors(order,factor)
      h_target_elements = MIN(adapt%mesh_size_max,h_map_elements*factor)
   END SUBROUTINE apply_estimator

   SUBROUTINE estimator_size_factors(order,factor)
      INTEGER, INTENT(IN) :: order
      REAL*8, INTENT(OUT) :: factor(:)
      REAL*8, ALLOCATABLE :: u_sol(:,:),u_star_sol(:,:)
      REAL*8 :: error_L2(SIZE(factor)),eg_L2
      INTEGER :: i
      ! X is in metres during adaptation. The stored q differentiates x/lscale.
      CALL post_process_matrix_solution(Mesh%X,Mesh%T,sol%u,sol%q/phys%lscale,u_sol,u_star_sol)
      ! Largest representable error ratio before taking the (p+1) root.
      factor = HUGE(1.d0)**(1.d0/(order+1))
      DO i=1,SIZE(adapt%param_est)
         CALL calculate_L2_error_two_sols_different_p_scalar_general(Mesh%X,Mesh%T,adapt%param_est(i), &
              u_sol,u_star_sol,error_L2,eg_L2)
         WHERE (error_L2>0.d0) factor = MIN(factor,(adapt%tol_est/error_L2)**(1.d0/(order+1)))
      ENDDO
   END SUBROUTINE estimator_size_factors

  SUBROUTINE calculate_L2_error_two_sols_different_p_scalar_general(X,T,error_param, u_sol,u_star_sol, error_L2, eg_L2)

    REAL*8, INTENT(IN)                :: X(:,:)
    INTEGER, INTENT(IN)               :: T(:,:)
    REAL*8, INTENT(IN)                :: u_sol(:,:), u_star_sol(:,:)
    INTEGER, INTENT(IN)               :: error_param
    REAL*8, INTENT(OUT)               :: error_L2(:)
    REAL*8, INTENT(OUT)               :: eg_L2
    TYPE(Reference_element_type)      :: refElv_star

    CALL create_reference_element(refElv_star,2,refElPol%Ndeg+1, verbose = 0)
    ! elemental error,global error, area elements
    CALL calculate_L2_error_two_sols_different_p_scalar(X,T,u_sol(:,error_param),refElPol,X,T,u_star_sol(:,error_param),refElv_star,error_L2,eg_L2, &
         local_sound=adapt%velocity_local_sound .AND. error_param==2)
    CALL free_reference_element_pol(refElv_star)

  ENDSUBROUTINE calculate_L2_error_two_sols_different_p_scalar_general

  SUBROUTINE post_process_matrix_solution(X,T,u,q,u_sol,u_star_sol)
    USE physics, ONLY: cons2phys
    REAL*8, INTENT(IN) :: X(:,:), u(:), q(:)
    INTEGER, INTENT(IN) :: T(:,:)
    REAL*8, ALLOCATABLE, INTENT(OUT) :: u_sol(:,:), u_star_sol(:,:)
    TYPE(Reference_element_type) :: reconstruction_ref_el
    REAL*8, ALLOCATABLE :: reconstructed(:,:)
    INTEGER :: nodes, higher_nodes

    CALL create_reference_element(reconstruction_ref_el,2,refElPol%Ndeg+1,verbose=0)
    nodes = SIZE(T,1)*SIZE(T,2)
    higher_nodes = SIZE(T,1)*reconstruction_ref_el%Nnodes2D
    ALLOCATE(reconstructed(phys%neq,higher_nodes))
    CALL reconstruct_conservative_fields(X,T,u,q,reconstruction_ref_el,reconstructed)
    CALL free_reference_element_pol(reconstruction_ref_el)

    ALLOCATE(u_sol(nodes,phys%npv),u_star_sol(higher_nodes,phys%npv))
    CALL cons2phys(TRANSPOSE(RESHAPE(u,[phys%neq,nodes])),u_sol)
    CALL cons2phys(TRANSPOSE(reconstructed),u_star_sol)
  END SUBROUTINE post_process_matrix_solution

  ! Build and solve each constrained reconstruction before reusing its matrices.
  SUBROUTINE reconstruct_conservative_fields(X,T,u,q,reconstruction_ref_el,reconstructed)
    USE LinearAlgebra, ONLY: solve_linear_system_sing
    REAL*8, INTENT(IN) :: X(:,:)
    INTEGER, INTENT(IN) :: T(:,:)
    TYPE(Reference_element_type), INTENT(IN) :: reconstruction_ref_el
    REAL*8, INTENT(IN) :: u(phys%neq,SIZE(T,2),SIZE(T,1))
    REAL*8, INTENT(IN) :: q(Mesh%ndim*phys%neq,SIZE(T,2),SIZE(T,1))
    REAL*8, INTENT(OUT) :: reconstructed(phys%neq*reconstruction_ref_el%Nnodes2D,SIZE(T,1))
    REAL*8 :: interpolation(reconstruction_ref_el%Nnodes2D,SIZE(T,2))
    REAL*8, ALLOCATABLE :: reconstruction_matrix(:,:), gradient_matrix(:,:), mean_matrix(:,:)
    REAL*8, ALLOCATABLE :: rhs(:), solution(:), values(:), gradients(:)
    INTEGER :: cell, dofs, system_size

    dofs = SIZE(reconstructed,1)
    system_size = dofs+phys%neq
    ALLOCATE(reconstruction_matrix(system_size,system_size),gradient_matrix(dofs,Mesh%ndim*dofs),mean_matrix(dofs,phys%neq))
    ALLOCATE(rhs(system_size),solution(system_size),values(dofs),gradients(Mesh%ndim*dofs))
    CALL compute_shape_functions_at_interp_points(refElPol%nDeg,reconstruction_ref_el%nDeg, &
                                                 reconstruction_ref_el%elemType,interpolation)

    DO cell=1,SIZE(T,1)
       CALL elemental_matrices(MATMUL(interpolation,X(T(cell,:),:)),reconstruction_ref_el, &
                               reconstruction_matrix(:dofs,:dofs),gradient_matrix,mean_matrix)
       reconstruction_matrix(:dofs,dofs+1:) = mean_matrix
       reconstruction_matrix(dofs+1:,:dofs) = TRANSPOSE(mean_matrix)
       reconstruction_matrix(dofs+1:,dofs+1:) = 0.d0

       ! HDG stores equation components consecutively at each node.
       values = RESHAPE(MATMUL(u(:,:,cell),TRANSPOSE(interpolation)),[dofs])
       gradients = RESHAPE(MATMUL(q(:,:,cell),TRANSPOSE(interpolation)),[Mesh%ndim*dofs])
       rhs(:dofs) = MATMUL(gradient_matrix,gradients)
       rhs(dofs+1:) = MATMUL(TRANSPOSE(mean_matrix),values)
       CALL solve_linear_system_sing(reconstruction_matrix,rhs,solution)
       reconstructed(:,cell) = solution(:dofs)
    END DO
  END SUBROUTINE reconstruct_conservative_fields

  SUBROUTINE elemental_matrices(Xe, refElv, Ke, Bte, int_Ne, Me)
    TYPE(Reference_element_type), INTENT(IN)               :: refElv
    REAL*8, DIMENSION(:,:), INTENT(IN)                     :: Xe
    REAL*8, DIMENSION(:, :), INTENT(INOUT)                 :: Ke, Bte, int_Ne
    REAL*8, DIMENSION(:, :), OPTIONAL, INTENT(INOUT)       :: Me
    REAL*8, ALLOCATABLE,DIMENSION(:,:)                     :: K_loc, Bx, By
    REAL*8, ALLOCATABLE,DIMENSION(:)                       :: int_N_loc, Nx_g, Ny_g
    REAL*8, DIMENSION(2, 2)                                :: J, invJ
    REAL*8                                                 :: xg, dvolu, detJ
    INTEGER                                                :: n_gauss, g


    ALLOCATE(K_loc(refElv%Nnodes2D,refElv%Nnodes2D))
    ALLOCATE(Bx(refElv%Nnodes2D,refElv%Nnodes2D))
    ALLOCATE(By(refElv%Nnodes2D,refElv%Nnodes2D))
    ALLOCATE(int_N_loc(refElv%Nnodes2D))
    ALLOCATE(Nx_g(refElv%Nnodes2D))
    ALLOCATE(Ny_g(refElv%Nnodes2D))

    Ke = 0.
    Bte = 0.
    int_Ne = 0.
    IF(PRESENT(Me)) THEN
       Me = 0.
    ENDIF
    K_loc = 0.
    Bx = 0.
    By = 0.
    int_N_loc = 0.
    Nx_g = 0.
    Ny_g = 0.
    xg = 0.
    dvolu = 0.
    detJ = 0.

    !Number of Gauss points in the interior
    n_gauss = refElv%NGauss2D

    ! VOLUME COMPUTATIONS: LOOP IN GAUSS POINTS
    DO g = 1, n_gauss
       !Shape functions and derivatives at the current integration point

       ! Jacobian
       J(1, 1) = dot_PRODUCT(refElv%Nxi2D(g, :), Xe(:, 1))
       J(1, 2) = dot_PRODUCT(refElv%Nxi2D(g, :), Xe(:, 2))
       J(2, 1) = dot_PRODUCT(refElv%Neta2D(g, :), Xe(:, 1))
       J(2, 2) = dot_PRODUCT(refElv%Neta2D(g, :), Xe(:, 2))

       detJ = J(1, 1)*J(2, 2) - J(1, 2)*J(2, 1)

       ! Gauss point position
       xg = dot_PRODUCT(refElv%N2d(g, :), Xe(:, 1))

       ! Integration weight
       dvolu = refElv%gauss_weights2D(g) * detJ

       IF (switch%axisym) THEN
          dvolu = dvolu*xg
       END IF

       ! x and y derivatives
       CALL invert_matrix(J, invJ)

       Nx_g = invJ(1, 1) * refElv%Nxi2D(g, :) + invJ(1, 2) * refElv%Neta2D(g, :)
       Ny_g = invJ(2, 1) * refElv%Nxi2D(g, :) + invJ(2, 2) * refElv%Neta2D(g, :)

       ! Contribution of the current integration point to the elemental matrix
       K_loc = K_loc + (TensorProduct(Nx_g, Nx_g) + TensorProduct(Ny_g,Ny_g)) * dvolu
       IF(PRESENT(Me)) THEN
          Me = Me + TensorProduct(refElv%N2D(g, :), refElv%N2D(g, :)) * dvolu
       ENDIF
       Bx = Bx + TensorProduct(Nx_g, refElv%N2D(g, :)) * dvolu
       By = By + TensorProduct(Ny_g, refElv%N2D(g, :)) * dvolu
       int_N_loc = int_N_loc + refElv%N2D(g, :)*dvolu
    ENDDO

    ! Expand the matrices
    CALL expand_matrix_A(K_loc, phys%neq, Ke)
    CALL expand_matrix_Bt(Bx, By, Bte)
    CALL expand_matrix_A(RESHAPE(int_N_loc, [SIZE(int_N_loc), 1]), phys%neq, int_Ne)

    DEALLOCATE(K_loc)
    DEALLOCATE(Bx)
    DEALLOCATE(By)
    DEALLOCATE(int_N_loc)
    DEALLOCATE(Nx_g)
    DEALLOCATE(Ny_g)

  CONTAINS

    PURE SUBROUTINE expand_matrix_A(A, n, res)
      REAL*8, INTENT(IN)                        :: A(:,:)
      INTEGER, INTENT(IN)                       :: n
      REAL*8, ALLOCATABLE, DIMENSION(:,:,:,:)   :: temp_1, temp_2
      REAL*8, INTENT(OUT)                       :: res(:,:)
      INTEGER                                   :: i, j, k, l


      ALLOCATE(temp_1(SIZE(A,1), SIZE(A,2),n ,n))
      ALLOCATE(temp_2(n, SIZE(A,1), n, SIZE(A,2)))


      temp_1 = 0.
      temp_2 = 0.
      res = 0.

      ! equivalent to matlab repmat res(:,:,1:n+1:n^2) = repmat(A, [1 1 n]);
      DO i = 1, n
         temp_1(:,:,i,i) = A
      ENDDO

      ! [1 2 3 4] --> [3 1 4 2]
      DO i = 1, SIZE(temp_1, 1)
         DO j = 1, SIZE(temp_1, 2)
            DO k = 1, SIZE(temp_1, 3)
               DO l = 1, SIZE(temp_1, 4)
                  temp_2(k, i, l, j) = temp_1(i, j, k, l)
               END DO
            END DO
         END DO
      END DO


      ! reshape
      res = RESHAPE(temp_2, [n*SIZE(A,1), n*SIZE(A,2)])

      DEALLOCATE(temp_1, temp_2)
    ENDSUBROUTINE expand_matrix_A

    PURE SUBROUTINE expand_matrix_Bt(Bx, By, B)
      REAL*8, INTENT(in)    :: Bx(:, :), By(:, :)
      REAL*8, INTENT(out)   :: B(:,:)
      INTEGER*4             :: i, k, j, n, m, neq_dim, neq, ndim

      neq_dim = phys%neq*Mesh%ndim
      neq = phys%neq
      ndim = Mesh%ndim

      n = SIZE(Bx, 1)
      m = SIZE(Bx, 2)
      B = 0.d0

      DO j = 1, m
         DO i = 1, n
            DO k = 1, neq
               B((i - 1)*neq + k, (j - 1)*neq_dim + 1 + (k - 1)*ndim) = Bx(i, j)
               B((i - 1)*neq + k, (j - 1)*neq_dim + 2 + (k - 1)*ndim) = By(i, j)
            END DO
         END DO
      END DO

    ENDSUBROUTINE expand_matrix_Bt

  ENDSUBROUTINE elemental_matrices

  ! To simplify implementation we assume the order of refEl2 > order of refEl1
  SUBROUTINE calculate_L2_error_two_sols_different_p_scalar(X1, T1, u1, refEl1, X2, T2, u2, refEl2, error, eg, local_sound)
    LOGICAL, OPTIONAL, INTENT(IN) :: local_sound
    LOGICAL :: use_sound
    TYPE(Reference_element_type), INTENT(IN)    :: refEl1, refEl2
    REAL*8, INTENT(IN)                          :: X1(:,:), X2(:,:)
    INTEGER, INTENT(IN)                         :: T1(:,:), T2(:,:)
    REAL*8, INTENT(IN)                          :: u1(:), u2(:)
    REAL*8, INTENT(OUT)                         :: error(:)
    REAL*8, INTENT(OUT)                         :: eg

    REAL*8                                      :: shapeFunctions_post(refEl2%Nnodes2D,refEl1%Nnodes2D)
    REAL*8                                      :: shapeFunctions_temp(refEl1%Nnodes2D,refEl2%NGauss2D,3), shapeFunctions(refEl2%NGauss2D,refEl1%Nnodes2D,3)
    REAL*8                                      :: error2(SIZE(T2,1)), sol_norm(SIZE(T2,1)), dom_area(SIZE(T2,1))
    REAL*8                                      :: Xe_p1(refEl1%Nnodes2D, SIZE(X1,2)), Xe_p2(refEl2%Nnodes2D, SIZE(X2,2))
    REAL*8                                      :: ue_p1(refEl1%Nnodes2D), ue_p2(refEl2%Nnodes2D)
    INTEGER                                     :: ind_p1(refEl1%Nnodes2D), ind_p2(refEl2%Nnodes2D)
    INTEGER                                     :: nnodes_p1, nnodes_p2, n_elements, iElem, i
    REAL*8                                      :: elem_area, elem_sol_norm, elem_error, totals(3)
#ifdef PARALL
      INTEGER                                     :: ierr
#endif

    use_sound = .FALSE.
    IF (PRESENT(local_sound)) use_sound = local_sound
    error2 = 0.
    sol_norm = 0.
    dom_area = 0.

    CALL compute_shape_functions_at_interp_points(refEl1%nDeg,refEl2%nDeg,refEl1%elemType,shapeFunctions_post)

    n_elements = SIZE(T2,1)

    nnodes_p1 = refEl1%Nnodes2D
    nnodes_p2 = refEl2%Nnodes2D

    CALL compute_shape_functions_at_points(refEl1, refEl2%gauss_points2D, shapeFunctions_temp)

    shapeFunctions(:,:,1) = TRANSPOSE(shapeFunctions_temp(:,:,1))
    shapeFunctions(:,:,2) = TRANSPOSE(shapeFunctions_temp(:,:,2))
    shapeFunctions(:,:,3) = TRANSPOSE(shapeFunctions_temp(:,:,3))

    DO iElem = 1, n_elements

       Xe_p2 = MATMUL(shapeFunctions_post,X2(T2(ielem,:),:))
       Xe_p1 = X1(T1(ielem,:),:)

       ind_p1 =  (/(i, i=(ielem-1)*nnodes_p1+1,ielem*nnodes_p1)/)
       ind_p2 =  (/(i, i=(ielem-1)*nnodes_p2+1,ielem*nnodes_p2)/)

       ue_p1 = u1(ind_p1)
       ue_p2 = u2(ind_p2)

       CALL compute_elemental_error(ue_p2,ue_p1,refEl2,refEl1,Xe_p2,Xe_p1,shapeFunctions,refEl2%gauss_points2D, elem_error, elem_sol_norm, elem_area)

       dom_area(ielem) = elem_area
       IF (use_sound) elem_sol_norm = integrated_sound_speed_squared(ielem, Xe_p1, refEl1)
       sol_norm(ielem) = elem_sol_norm
       error2(ielem) = elem_error

    ENDDO

#ifdef PARALL
    ! Ghost values are needed locally, but global norms must count each element once.
    totals(1) = SUM(error2, MASK=Mesh%ghostElems .EQ. 0)
    totals(2) = SUM(sol_norm, MASK=Mesh%ghostElems .EQ. 0)
    totals(3) = SUM(dom_area, MASK=Mesh%ghostElems .EQ. 0)
    CALL MPI_ALLREDUCE(MPI_IN_PLACE, totals, SIZE(totals), MPI_REAL8, &
         MPI_SUM, MPI_COMM_WORLD, ierr)
#else
    totals = (/SUM(error2), SUM(sol_norm), SUM(dom_area)/)
#endif

    IF(use_sound .OR. adapt%difference .EQ. 0) THEN
       ! relative error
       error = SQRT(error2/sol_norm)

    ELSEIF(adapt%difference .EQ. 1) THEN
       error = SQRT(error2/totals(2)*totals(3)/dom_area)

    ELSE
       WRITE(*,*) "Choice of relative/absolute difference for the adaptivity not valid. STOP."
       STOP
    ENDIF

    eg = SQRT(totals(1)/totals(3))

  ENDSUBROUTINE calculate_L2_error_two_sols_different_p_scalar

  FUNCTION integrated_sound_speed_squared(element, coordinates, ref) RESULT(integral)
    USE physics, ONLY: cons2phys
    INTEGER, INTENT(IN) :: element
    REAL*8, INTENT(IN) :: coordinates(:,:)
    TYPE(Reference_element_type), INTENT(IN) :: ref
    REAL*8 :: integral, nodal(ref%Nnodes2D,phys%neq), physical(ref%NGauss2D,phys%npv)
    INTEGER :: count, first

    count = SIZE(nodal)
    first = (element-1)*count
    nodal = TRANSPOSE(RESHAPE(sol%u(first+1:first+count), [phys%neq,ref%Nnodes2D]))
    CALL cons2phys(MATMUL(ref%N2D,nodal), physical)
    integral = DOT_PRODUCT(cell_area_weights(ref,coordinates),physical(:,pv_sound_speed)**2)
  END FUNCTION integrated_sound_speed_squared

  SUBROUTINE compute_elemental_error(ue_p2, ue_p1, refEl2, refEl1, Xe_p2, Xe_p1, n, coordGauss, elem_error, sol_norm, elem_area)
    TYPE(Reference_element_type), INTENT(IN)           :: refEl2, refEl1
    REAL*8, DIMENSION(:), INTENT(IN)                   :: ue_p2, ue_p1
    REAL*8, DIMENSION(:,:,:), INTENT(INOUT)            :: n
    REAL*8, DIMENSION(:, :), INTENT(IN)                :: Xe_p2, Xe_p1
    REAL*8, DIMENSION(:, :), INTENT(IN)                :: coordGauss
    REAL*8, INTENT(OUT)                                :: elem_error, sol_norm, elem_area

    REAL*8, DIMENSION(refEl2%NGauss2D,refEl2%Ndim)     :: xyg_p2, xyg_p1, xyg_err
    REAL*8, DIMENSION(refEl2%Ndim,refEl2%NGauss2D)     :: gxy0,gxy
    REAL*8, DIMENSION(refEl2%NGauss2D)                 :: dvolu, ueg_p1, ueg_p2, err_gauss
    LOGICAL                                            :: convergence

    dvolu = cell_area_weights(refEl2, Xe_p2)

    ! check gauss point position
    xyg_p2 = MATMUL(refEl2%N2D, Xe_p2)
    xyg_p1 = MATMUL(n(:, :, 1), Xe_p1)
    xyg_err = (xyg_p2 - xyg_p1)

    IF (MAXVAL(ABS(xyg_err)) .GT. 1e-10) THEN
       gxy0 = TRANSPOSE(coordGauss)

       CALL recompute_gauss_points(Xe_p1,xyg_p2,refEl1,gxy0,n, gxy,convergence)

       IF (.NOT. convergence) THEN
          WRITE(*,*) "Recomputation of Gauss points failed (not converged). STOP."
          STOP
       ENDIF
    ENDIF

    ueg_p2 = MATMUL(refEl2%N2D,ue_p2)
    ueg_p1 = MATMUL(n(:,:,1),ue_p1)
    err_gauss = ueg_p2-ueg_p1
    elem_error = DOT_PRODUCT(err_gauss,dvolu*err_gauss)
    elem_area = SUM(dvolu)
    sol_norm = DOT_PRODUCT(ueg_p2,dvolu*ueg_p2)

  ENDSUBROUTINE compute_elemental_error

  SUBROUTINE recompute_gauss_points(Xe_M, xyg_g, refEl1, gxy0, n, gxy, convergence)
    TYPE(Reference_element_type), INTENT(IN)    :: refEl1
    REAL*8, DIMENSION(:, :), INTENT(IN)         :: Xe_M, xyg_g
    REAL*8, DIMENSION(:,:)                      :: gxy0
    REAL*8, DIMENSION(:,:), INTENT(OUT)         :: gxy
    REAL*8, DIMENSION(:,:,:), INTENT(INOUT)     :: n
    LOGICAL, INTENT(OUT)                        :: convergence
    ! Declarations for other variables used in the subroutine
    REAL*8                                      :: res_x(SIZE(gxy0,1),SIZE(gxy0,2)), res_fun(SIZE(xyg_g,1), SIZE(xyg_g,2)), ac(SIZE(Xe_M,1),SIZE(Xe_M,2)), bd(SIZE(Xe_M,1),SIZE(Xe_M,2))
    REAL*8                                      :: ac_perm(SIZE(ac,2),1,SIZE(ac,1)), bd_perm(SIZE(bd,2),1,SIZE(bd,1))
    REAL*8                                      :: Vand(SIZE(Xe_M,1),SIZE(Xe_M,1)), invVand(SIZE(Xe_M,1),SIZE(Xe_M,1))
    REAL*8                                      :: invDetJ(1,1,SIZE(n,1)), invJ(2,2,SIZE(n,1)), aux(1,2,SIZE(n,1))
    REAL*8                                      :: p(SIZE(Xe_M,1),SIZE(n,1)), dpxi(SIZE(Xe_M,1),SIZE(n,1)), dpeta(SIZE(Xe_M,1),SIZE(n,1)), shapeFunctions(3*SIZE(n,1),SIZE(Xe_M,1))
    INTEGER                                     :: n_gauss, max_iter, iter,i, j
    REAL*8                                      :: tol


    ! Determine n_gauss, max_iter, tol, etc.
    n_gauss =  SIZE(n,1)
    iter = 1
    convergence = .TRUE.
    res_x = 1.0d0
    res_fun = 1.0d0
    max_iter = 10
    tol = 1e-10
    gxy = gxy0

    CALL vandermonde_2d(Vand,refEl1)
    CALL invert_matrix(Vand,invVand)

    DO WHILE (MAXVAL(ABS(res_fun)) > tol .AND. MAXVAL(ABS(res_x)) > tol .AND. iter < max_iter)

       ac = MATMUL(n(:, :, 2), Xe_M)
       bd = MATMUL(n(:, :, 3), Xe_M)

       invDetJ(1,1,:) = 1.0d0 / (ac(:, 1) * bd(:, 2) - bd(:, 1) * ac(:,2))

       ! permute [1 2] --> [2 3 1]
       DO i = 1, SIZE(ac,1)
          DO j = 1, SIZE(ac,2)
             ac_perm(j, 1, i) = ac(i, j)
             bd_perm(j, 1, i) = bd(i, j)
          END DO
       END DO

       invJ(1, 1, :) = (bd_perm(2, 1, :) - bd_perm(1, 1, :)) * invDetJ(1, 1, :)
       invJ(2, 1, :) = (-ac_perm(2, 1, :) + ac_perm(1, 1, :)) * invDetJ(1, 1, :)

       aux(1,:,:) = TRANSPOSE(xyg_g - MATMUL(n(:, :, 1), Xe_M))
       gxy = gxy0 + RESHAPE(SUM(invJ*aux, 2), [2, n_gauss])

       CALL orthopoly2d_deriv(gxy(i,1), gxy(i,2), refEl1%nDeg, n_gauss, p, dpxi, dpeta)

       shapeFunctions = TRANSPOSE(MATMUL(invVand, RESHAPE([p,dpxi,dpeta],[3*SIZE(Xe_M,1), SIZE(n,1)])))

       n(:, :, 1) = shapeFunctions(:, :)
       n(:, :, 2) = shapeFunctions(n_gauss + 1:2 * n_gauss, :)
       n(:, :, 3) = shapeFunctions(2 * n_gauss + 1:, :)

       res_fun = xyg_g - MATMUL(n(:, :, 1), Xe_M)
       res_x = gxy - gxy0
       gxy0 = gxy
       iter = iter + 1
    END DO

    IF (iter == max_iter) convergence = .FALSE.

  ENDSUBROUTINE recompute_gauss_points

END MODULE adaptivity_estimator_module

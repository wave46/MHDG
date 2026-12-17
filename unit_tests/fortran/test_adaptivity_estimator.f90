PROGRAM test_adaptivity_estimator
  USE globals
  USE MPI_OMP, ONLY: MPIvar
  USE reference_element, ONLY: create_reference_element, free_reference_element_pol
  USE adaptivity_estimator_module, ONLY: reconstruct_conservative_fields, apply_estimator, &
       estimate_field_error, post_process_matrix_solution, estimator_size_factors
  USE adaptivity_common_module, ONLY: combine_h_target_ind_est, calculate_h_map_elements
  USE mpi, ONLY: MPI_INIT, MPI_FINALIZE, MPI_COMM_RANK, MPI_COMM_SIZE, MPI_COMM_WORLD
  USE, INTRINSIC :: ieee_arithmetic, ONLY: ieee_is_finite
  IMPLICIT NONE

  TYPE(Reference_element_type) :: reconstruction_ref_el
  REAL*8, ALLOCATABLE :: saved_gradient(:)
  REAL*8 :: h(1), target(1), scale, density, gradient(5), coefficients(5)
  REAL*8 :: mixed_h(4), estimator_target(4), indicator_target(4), mixed_target(4)
  INTEGER :: n, ns, i, j, scale_case, norm_case, ierr

  CALL check_triangle_lengths()
  CALL check_curved_triangle_jacobian()
  CALL MPI_INIT(ierr)
  CALL MPI_COMM_RANK(MPI_COMM_WORLD, MPIvar%glob_id, ierr)
  CALL MPI_COMM_SIZE(MPI_COMM_WORLD, MPIvar%glob_size, ierr)
  IF (MPIvar%glob_size /= 1) ERROR STOP 'estimator unit driver requires one MPI rank'
  utils%printint = 0
  Mesh%ndim = 2
  Mesh%elemType = 0
  Mesh%Nelems = 1
  Mesh%Nnodes = 15
  Mesh%Nnodesperelem = 15
  ALLOCATE(Mesh%X(15,2), Mesh%T(1,15))
#ifdef PARALL
  Mesh%Nno_glob = Mesh%Nnodes
  ALLOCATE(Mesh%loc2glob_nodes(15),Mesh%ghostElems(1))
  Mesh%loc2glob_nodes = [(i,i=1,15)]
  Mesh%ghostElems = 0
#endif
  Mesh%T(1,:) = [(i,i=1,15)]
  CALL create_reference_element(refElPol, 2, 4, verbose=0)
  CALL create_reference_element(reconstruction_ref_el, 2, 5, verbose=0)
  n = refElPol%Nnodes2D
  ns = reconstruction_ref_el%Nnodes2D
  Mesh%X(:,1) = 2.d0 + 0.0282842712474619d0*(refElPol%coord2D(:,1)+1.d0)
  Mesh%X(:,2) = 0.0282842712474619d0*(refElPol%coord2D(:,2)+1.d0)

  CALL check_cell_reconstruction()

  ! The production estimator receives X in metres and q with respect to x/L.
  ! This varying density with constant primitive velocity/temperatures is
  ! exactly reconstructible; all requested fields must permit the 20 cm cap.
  phys%neq = 5
  phys%npv = 11
  phys%Mref = 12.d0
  phys%idx_rhon_eq = 5
  phys%idx_rhon_pv = 11
#ifdef NEUTRAL
  CALL check_neutral_gradient_indicator()
  CALL check_relative_gradient_tensor()
  CALL check_gradient_sizing()
#endif
  switch%axisym = .TRUE.
  ALLOCATE(sol%u(n*5),sol%q(n*10),saved_gradient(n*10))
  adapt%param_est = default_adapt_fields
  adapt%tol_est = 0.05d0
  coefficients = [1.d0,0.2d0,25.02d0,20.d0,0.01d0]
  gradient = 8.d0*coefficients
  DO i=1,n
    density = 1.d0 + 8.d0*(Mesh%X(i,1)-2.d0) - 4.d0*Mesh%X(i,2)
    sol%u((i-1)*5+1:i*5) = density*coefficients
  END DO
  h = 0.08d0
  DO scale_case=1,3
    SELECT CASE(scale_case)
    CASE(1)
      scale = 1.d0
    CASE(2)
      scale = 0.001901d0
    CASE(3)
      scale = 0.03d0
    END SELECT
    phys%lscale = scale
    DO i=1,n
      DO j=1,5
        sol%q((i-1)*10+(j-1)*2+1) = scale*gradient(j)
        sol%q((i-1)*10+(j-1)*2+2) = -0.5d0*scale*gradient(j)
      END DO
    END DO
    saved_gradient = sol%q
    DO norm_case=0,1
      adapt%difference = norm_case
      CALL apply_estimator(h,4,target)
      IF (.NOT. ALL(ieee_is_finite(target))) ERROR STOP 'nonfinite estimator target'
      IF (ABS(target(1)-0.2d0) > 1.d-12) THEN
        WRITE(*,*) 'Affine target failed: length scale=',scale,' difference=',norm_case,' target=',target
        ERROR STOP 'estimator length-unit consistency and 20 cm cap'
      ENDIF
      IF (ANY(sol%q /= saved_gradient)) ERROR STOP 'estimator changed stored solver gradients'
    END DO
  END DO
  CALL check_estimator_scaling()
  CALL check_velocity_normalization()
  CALL free_reference_element_pol(reconstruction_ref_el)
  CALL free_reference_element_pol(refElPol)
  ! Both active requests compete; an inactive indicator permits coarsening.
  mixed_h = [0.134d0,0.1d0,0.05d0,0.05d0]
  estimator_target = [0.037599d0,0.08d0,0.2d0,0.2d0]
  indicator_target = [0.067d0,0.05d0,0.05d0,0.05d0+5.d-11]
  CALL combine_h_target_ind_est(mixed_h,estimator_target,indicator_target,mixed_target)
  IF (MAXVAL(ABS(mixed_target-[0.037599d0,0.05d0,0.2d0,0.2d0])) > 1.d-12) &
       ERROR STOP 'mixed targets must keep stronger refinement and inactive-indicator coarsening'
  CALL MPI_FINALIZE(ierr)
  WRITE(*,*) 'adaptivity estimator: equation layouts, length scales, physical fields, cap and mixed targets PASS'
CONTAINS
  SUBROUTINE check_cell_reconstruction()
    INTEGER, PARAMETER :: sizes(4) = [5,2,6,1]
    REAL*8 :: coordinates(2*n,2), higher_coordinates(ns,2), slope(2), offset
    REAL*8, ALLOCATABLE :: u(:,:,:), q(:,:,:,:), reconstructed(:,:,:), expected(:,:,:)
    INTEGER :: cells(2,n), cell, node, eq, neq, layout, axisym_case

    cells(1,:) = Mesh%T(1,:)
    cells(2,:) = cells(1,:) + n
    DO cell=1,2
       coordinates(cells(cell,:),:) = cell + cell*refElPol%coord2D
    ENDDO
    DO axisym_case=0,1
       switch%axisym = axisym_case==1
       DO layout=1,SIZE(sizes)
          neq = sizes(layout)
          phys%neq = neq
          ALLOCATE(u(neq,n,2),q(2,neq,n,2),reconstructed(neq,ns,2),expected(neq,ns,2))
          DO cell=1,2
             higher_coordinates = cell + cell*reconstruction_ref_el%coord2D
             DO eq=1,neq
                offset = 2.d0*eq+cell
                slope = [0.3d0*cell*eq,-0.1d0*(eq+cell)]
                u(eq,:,cell) = offset + MATMUL(coordinates(cells(cell,:),:),slope)
                DO node=1,n
                   q(:,eq,node,cell) = slope
                ENDDO
                expected(eq,:,cell) = offset + MATMUL(higher_coordinates,slope)
             ENDDO
          ENDDO
          CALL reconstruct_conservative_fields(coordinates,cells,u,q,reconstruction_ref_el,reconstructed)
          IF (.NOT.ALL(ieee_is_finite(reconstructed))) ERROR STOP 'nonfinite estimator reconstruction'
          IF (MAXVAL(ABS(reconstructed-expected))>2.d-10) ERROR STOP 'affine reconstruction mixed cells or equations'
          DEALLOCATE(u,q,reconstructed,expected)
       ENDDO
    ENDDO
  END SUBROUTINE check_cell_reconstruction

  SUBROUTINE check_curved_triangle_jacobian()
    USE reference_element, ONLY: bernstein_basis
    USE LinearAlgebra, ONLY: invert_matrix
    USE adaptivity_mesher_module, ONLY: positive_triangle_jacobian
    INTEGER, PARAMETER :: p=8,n=(p+1)*(p+2)/2
    REAL*8 :: b(n,3),xy(n,2),transform(n,n)
    INTEGER :: i,j,k

    k=0
    DO i=0,p
       DO j=0,p-i
          k=k+1
          b(k,:)=REAL([i,j,p-i-j],8)/p
       ENDDO
    ENDDO
    CALL invert_matrix(bernstein_basis(b,p),transform)
    ! A thin curved triangle far from the origin, followed by a fold at r=0.
    xy(:,1)=5.d0+1.d-3*b(:,1)
    xy(:,2)=-2.d0+1.d-5*b(:,2)*(1.d0+0.3d0*b(:,1))
    IF (.NOT.positive_triangle_jacobian(p,transform,xy)) ERROR STOP 'positive curved mapping rejected'
    xy(:,2)=-2.d0+1.d-5*b(:,2)*(b(:,1)-0.02d0)
    IF (positive_triangle_jacobian(p,transform,xy)) ERROR STOP 'fold near triangle edge certified'
  END SUBROUTINE check_curved_triangle_jacobian

  SUBROUTINE check_gradient_sizing()
    USE adaptivity_alignment_module, ONLY: checkpoint_vertex_shapes
    USE adaptivity_general_module, ONLY: calculate_mesh_targets
    USE adaptivity_common_module, ONLY: vertex_target_widths
    REAL*8, ALLOCATABLE :: shape(:,:), base_width(:), estimator_width(:), inverse_length(:)
    REAL*8 :: cell_width(1), width(n), shared_width(4)
    INTEGER :: corners(2,3)

    ALLOCATE(sol%u_conv(5*n),sol%q_conv(10*n),sol%u(5*n),sol%q(10*n))
    ! Te and neutral density have perpendicular relative gradients of 4/m and 2/m.
    sol%u_conv = 1.d0
    sol%u_conv(2::5) = 0.d0
    phys%lscale = 0.025d0
    sol%q_conv = 0.d0
    sol%q_conv(7::10) = 4.d0*phys%lscale
    sol%q_conv(10::10) = 2.d0*phys%lscale
    sol%u = sol%u_conv
    sol%q = 0.d0
    adapt%gradient_fields = [8,11]
    adapt%align_mesh = .TRUE.
    adapt%alignment_max_stretch = 10.d0
    adapt%gradient_spacing_ratio = 0.1d0
    adapt%evaluator = 3
    adapt%shockcp_adapt = 1
    adapt%quant_ind = 1
    adapt%n_quant_ind = [1]
    adapt%thr_ind = 1.d-8
    CALL calculate_mesh_targets(4,cell_width,shape,base_width,estimator_width)
    CALL vertex_target_widths(cell_width,Mesh%T(:,1:3),width,base_width)
    IF (MAXVAL(ABS(width(:3)-0.1d0))>1.d-12) ERROR STOP 'unmarked triangle should coarsen to p*eta*L'
    IF (MAXVAL(ABS(shape(:,:3)-SPREAD([1.d0,0.d0,0.25d0],2,3)))>1.d-12) ERROR STOP 'checkpoint gradient axes'

    ! Mark only the live iterate. Each leg has length 0.08/sqrt(2) metres.
    sol%u(5*(n-1)+1) = 8.d0
    CALL calculate_mesh_targets(4,cell_width,shape,base_width,estimator_width)
    CALL vertex_target_widths(cell_width,Mesh%T(:,1:3),width,base_width)
    IF (MAXVAL(ABS(width(:3)-0.04d0*SQRT(1.25d0/2.d0)))>1.d-12) ERROR STOP 'indicator halves metric length'
    adapt%gradient_spacing_ratio = 0.01d0
    CALL calculate_mesh_targets(4,cell_width,shape,base_width,estimator_width)
    CALL vertex_target_widths(cell_width,Mesh%T(:,1:3),width,base_width)
    IF (MAXVAL(ABS(width(:3)-0.01d0))>1.d-12) ERROR STOP 'shorter gradient width must win'

    adapt%gradient_spacing_ratio = 0.1d0
    adapt%align_mesh = .FALSE.
    CALL checkpoint_vertex_shapes(shape,inverse_length)
    IF (ALLOCATED(shape)) ERROR STOP 'isotropic checkpoint allocated vertex shapes'
    IF (MAXVAL(ABS(inverse_length(:3)-4.d0))>1.d-12) ERROR STOP 'isotropic checkpoint gradient length'
    CALL calculate_mesh_targets(4,cell_width,shape,base_width,estimator_width)
    CALL vertex_target_widths(cell_width,Mesh%T(:,1:3),width,base_width)
    IF (ALLOCATED(shape) .OR. MAXVAL(ABS(width(:3)-0.04d0))>1.d-12) ERROR STOP 'isotropic half-width'
    adapt%shockcp_adapt = 0
    adapt%gradient_fields = [1]
    CALL calculate_mesh_targets(4,cell_width,shape,base_width,estimator_width)
    CALL vertex_target_widths(cell_width,Mesh%T(:,1:3),width,base_width)
    IF (ANY(width(:3)/=0.2d0)) ERROR STOP 'uniform checkpoint reaches the default maximum width'

    ! With fixed density, halving the gradient doubles the requested width.
    sol%q_conv(1::10) = 10.d0*phys%lscale
    CALL calculate_mesh_targets(4,cell_width,shape,base_width,estimator_width)
    CALL vertex_target_widths(cell_width,Mesh%T(:,1:3),width,base_width)
    IF (MAXVAL(ABS(width(:3)-0.04d0))>1.d-12) ERROR STOP 'steep gradient width'
    sol%q_conv(1::10) = 5.d0*phys%lscale
    CALL calculate_mesh_targets(4,cell_width,shape,base_width,estimator_width)
    CALL vertex_target_widths(cell_width,Mesh%T(:,1:3),width,base_width)
    IF (MAXVAL(ABS(width(:3)-0.08d0))>1.d-12) ERROR STOP 'weaker gradient permits coarsening'
    sol%q_conv(1::10) = phys%lscale
    CALL calculate_mesh_targets(4,cell_width,shape,base_width,estimator_width)
    CALL vertex_target_widths(cell_width,Mesh%T(:,1:3),width,base_width)
    IF (ANY(width(:3)/=0.2d0)) ERROR STOP 'weak finite gradient reaches the default maximum width'
    sol%q_conv(1::10) = 1.d6*phys%lscale
    CALL calculate_mesh_targets(4,cell_width,shape,base_width,estimator_width)
    CALL vertex_target_widths(cell_width,Mesh%T(:,1:3),width,base_width)
    IF (ANY(width(:3)/=default_mesh_size_min)) ERROR STOP 'steep gradient reaches the default minimum width'

    ! A marked cell limits its shared corners, leaving the far vertex free to coarsen.
    corners(1,:) = [1,2,3]
    corners(2,:) = [1,3,4]
    CALL vertex_target_widths([0.04d0,0.2d0],corners,shared_width,[0.12d0,0.01d0,0.2d0,0.17d0])
    IF (ANY(shared_width/=[0.04d0,0.01d0,0.04d0,0.17d0])) ERROR STOP 'shared vertex half-width'
    ! Shared corners average estimator requests before taking gradient and indicator bounds.
    CALL vertex_target_widths([0.04d0,0.2d0],corners,shared_width,[0.12d0,0.01d0,0.2d0,0.17d0], &
                              [0.18d0,0.06d0])
    IF (MAXVAL(ABS(shared_width-[0.04d0,0.01d0,0.04d0,0.06d0]))>1.d-12) ERROR STOP 'three competing vertex widths'
    CALL vertex_target_widths([0.2d0,0.2d0],corners,shared_width,[0.2d0,0.2d0,0.2d0,0.2d0], &
                              [0.18d0,0.06d0])
    IF (MAXVAL(ABS(shared_width-[0.12d0,0.18d0,0.12d0,0.06d0]))>1.d-12) ERROR STOP 'average at shared corners'
    adapt%evaluator = evaluator_gradient_estimator
    adapt%param_est = [1]
    adapt%tol_est = 1.d-5
    adapt%difference = 1
    CALL calculate_mesh_targets(4,cell_width,shape,base_width,estimator_width)
    IF (ANY(cell_width/=adapt%mesh_size_max) .OR. .NOT.ALLOCATED(estimator_width)) &
         ERROR STOP 'disabling the indicator must keep the estimator active'
    DEALLOCATE(adapt%param_est)
    DEALLOCATE(sol%u_conv,sol%q_conv,sol%u,sol%q,adapt%n_quant_ind,adapt%gradient_fields)
    adapt%evaluator = 0
    adapt%gradient_spacing_ratio = 0.d0
  END SUBROUTINE check_gradient_sizing

  SUBROUTINE check_relative_gradient_tensor()
    USE adaptivity_alignment_module, ONLY: relative_gradient_tensor, gradient_shape
    REAL*8 :: state(5*n), grad(10*n), tensor(3), shape(3), inverse_length
    REAL*8, PARAMETER :: tol = 1.d-11
    REAL*8, PARAMETER :: electron_tensor(3) = [9.d0,12.d0,16.d0]

    ! Parallel flow is zero, both thermal energies per particle are 3, and cs^2 = 4.
    phys%lscale = 0.025d0
    state = 1.d0
    state(2::5) = 0.d0
    state(3::5) = 3.d0
    state(4::5) = 3.d0
    grad = 0.d0
    grad(3::10) = 2.d0*phys%lscale
    grad(7::10) = 9.d0*phys%lscale
    grad(8::10) = 12.d0*phys%lscale
    CALL relative_gradient_tensor(Mesh%X,state,grad,[2],tensor)
    IF (MAXVAL(ABS(tensor-[1.d0,0.d0,0.d0]))>tol) ERROR STOP 'velocity tensor at zero flow'

    ! Relative electron-temperature gradient (3,4) per metre gives a 0.2 m length.
    CALL relative_gradient_tensor(Mesh%X,state,grad,[8],tensor)
    IF (MAXVAL(ABS(tensor-electron_tensor))>tol) ERROR STOP 'electron-temperature tensor'
    CALL gradient_shape(tensor,5.d0,shape,inverse_length)
    IF (ABS(inverse_length-5.d0)>tol) ERROR STOP 'shortest gradient length'
    IF (MAXVAL(ABS(shape-[0.3856d0,0.4608d0,0.6544d0]))>tol) ERROR STOP 'rotated 5:1 shape'

    ! Electron pressure has a different field ID. Its relative tensor also
    ! stays the same when its magnitude and gradient change by a common factor.
    state(4::5) = 100.d0*state(4::5)
    grad(7::10) = 100.d0*grad(7::10)
    grad(8::10) = 100.d0*grad(8::10)
    CALL relative_gradient_tensor(Mesh%X,state,grad,[6],tensor)
    IF (MAXVAL(ABS(tensor-electron_tensor))>tol) ERROR STOP 'field scaling changed relative tensor'

    grad(9::10) = -4.d0*phys%lscale
    grad(10::10) = 3.d0*phys%lscale
    CALL relative_gradient_tensor(Mesh%X,state,grad,[8,11],tensor)
    IF (MAXVAL(ABS(tensor-[25.d0,0.d0,25.d0]))>tol) ERROR STOP 'crossing temperature and neutral gradients'
    CALL gradient_shape(tensor,5.d0,shape,inverse_length)
    IF (MAXVAL(ABS(shape-[1.d0,0.d0,1.d0]))>tol) ERROR STOP 'equal crossing gradients should be isotropic'

    ! For neutral density 1 + barycentric coordinate, its triangle mean square is 11/6.
    state(5::5) = 1.d0+0.5d0*(refElPol%coord2D(:,1)+1.d0)
    CALL relative_gradient_tensor(Mesh%X,state,grad,[11],tensor)
    IF (MAXVAL(ABS(tensor-[16.d0,-12.d0,9.d0]*6.d0/11.d0))>tol) ERROR STOP 'cell RMS normalization'

    CALL relative_gradient_tensor(Mesh%X,state,grad,[1],tensor)
    CALL gradient_shape(tensor,5.d0,shape,inverse_length)
    IF (inverse_length/=0.d0 .OR. ANY(shape/=[1.d0,0.d0,1.d0])) ERROR STOP 'uniform density shape'
  END SUBROUTINE check_relative_gradient_tensor

  SUBROUTINE check_neutral_gradient_indicator()
    USE adaptivity_indicator_module, ONLY: find_oscillations_elements
    REAL*8 :: flagged(1), density_score(1), neutral_score(1)

    ALLOCATE(sol%u(5*n),sol%q(10*n),adapt%n_quant_ind(1))
    sol%u = 1.d0
    sol%q = 0.d0
    ! Give plasma density and the y gradient of neutral density the same nodal signal.
    sol%u(5*(n-1)+1) = 8.d0
    sol%q(10::10) = sol%u(1::5)
    adapt%thr_ind = 1.d-8
    adapt%quant_ind = 1
    adapt%n_quant_ind = [1]
    CALL find_oscillations_elements(flagged,density_score)
    IF (flagged(1)/=1.d0 .OR. density_score(1)<=-100.d0) ERROR STOP 'reference density signal must flag the triangle'

    adapt%quant_ind = 2
    adapt%n_quant_ind = [phys%idx_rhon_pv]
    CALL find_oscillations_elements(flagged,neutral_score)
    IF (flagged(1)/=1.d0 .OR. .NOT.(ABS(neutral_score(1)-density_score(1))<1.d-13)) &
         ERROR STOP 'neutral gradient must reproduce the density indicator'

    ! Zero the neutral gradient while keeping the oscillating plasma density.
    sol%q(10::10) = 0.d0
    adapt%quant_ind = 3
    CALL find_oscillations_elements(flagged,neutral_score)
    IF (flagged(1)/=0.d0 .OR. neutral_score(1)/=-100.d0) ERROR STOP 'constant neutral field must remain unflagged'
    DEALLOCATE(sol%u,sol%q,adapt%n_quant_ind)
  END SUBROUTINE check_neutral_gradient_indicator

  SUBROUTINE check_triangle_lengths()
    REAL*8 :: x(3,2),shape(3,3),length(1)
    INTEGER :: triangle(1,3)
    triangle(1,:) = [1,2,3]
    x(:,1) = [0.d0,4.d0,0.d0]
    x(:,2) = [0.d0,0.d0,1.d0]
    CALL calculate_h_map_elements(x,triangle,length)
    IF (ABS(length(1)-SQRT(17.d0))>1.d-12) ERROR STOP 'scalar edge length'

    ! The three vertex tensors average to diag(1/16,1).
    shape = SPREAD([1.d0/16.d0,0.d0,1.d0],2,3)
    shape(1,:) = [1.d0,2.d0,3.d0]/32.d0
    CALL calculate_h_map_elements(x,triangle,length,shape)
    IF (ABS(length(1)-SQRT(2.d0))>1.d-12) ERROR STOP 'metric edge length'

    ! Rotating both the triangle and its metric leaves the length unchanged.
    x(:,1) = [0.d0,4.d0,-1.d0]/SQRT(2.d0)
    x(:,2) = [0.d0,4.d0,1.d0]/SQRT(2.d0)
    shape = SPREAD([17.d0,-15.d0,17.d0]/32.d0,2,3)
    CALL calculate_h_map_elements(x,triangle,length,shape)
    IF (ABS(length(1)-SQRT(2.d0))>1.d-12) ERROR STOP 'rotated metric edge length'
  END SUBROUTINE check_triangle_lengths

  SUBROUTINE check_estimator_scaling()
    REAL*8, ALLOCATABLE :: low(:,:), high(:,:)
    REAL*8 :: error(1),global_error,worst_error,factor(1),expected_factor
    INTEGER :: field

    ! Zero HDG gradients give a constant reconstruction of the varying density.
    sol%q = 0.d0
    adapt%tol_est = 1.d-5
    CALL post_process_matrix_solution(Mesh%X,Mesh%T,sol%u,sol%q,reconstruction_ref_el,low,high)
    worst_error = 0.d0
    DO field=1,SIZE(adapt%param_est)
       CALL estimate_field_error(Mesh%X,Mesh%T,adapt%param_est(field), &
            reconstruction_ref_el,low,high,error,global_error)
       worst_error = MAX(worst_error,error(1))
    ENDDO
    IF (worst_error<=adapt%tol_est) ERROR STOP 'fixture must request refinement'
    expected_factor = (adapt%tol_est/worst_error)**(1.d0/5.d0)
    CALL estimator_size_factors(4,factor)
    IF (ABS(factor(1)-expected_factor)>1.d-12) ERROR STOP 'most restrictive field sets size factor'
    CALL apply_estimator(h,4,target)
    IF (ABS(target(1)-h(1)*expected_factor)>1.d-12) ERROR STOP 'uncapped estimator target'
  END SUBROUTINE check_estimator_scaling

  SUBROUTINE check_velocity_normalization()
    REAL*8 :: low(2*n,11), high(2*ns,11), error(2), global_error, energy, expected_density(2)
    REAL*8 :: coordinates(2*n,2)
    INTEGER :: cells(2,n), node, mode

    ! Two equal-area cells. In the first, c_s^2 = 4 + 3*xi with mean 5
    ! (xi is a barycentric coordinate). In the second, c_s^2 = 9.
    cells(1,:) = Mesh%T(1,:)
    cells(2,:) = cells(1,:)+n
    DEALLOCATE(sol%u)
    ALLOCATE(sol%u(2*n*phys%neq))
#ifdef PARALL
    DEALLOCATE(Mesh%ghostElems)
    ALLOCATE(Mesh%ghostElems(2))
    Mesh%ghostElems = 0
#endif
    DO node=1,n
       energy = 3.d0 + 2.25d0*(refElPol%coord2D(node,1)+1.d0)/2.d0
       sol%u(5*node-4:5*node) = [1.d0,0.d0,energy,energy,0.1d0]
       sol%u(5*(n+node)-4:5*(n+node)) = [1.d0,0.d0,6.75d0,6.75d0,0.1d0]
    END DO
    coordinates(:n,:) = Mesh%X
    coordinates(n+1:,:) = Mesh%X
    coordinates(n+1:,1) = coordinates(n+1:,1)+1.d0
    low = 0.d0
    high = 0.d0
    high(:,2) = 1.d0
    low(:n,1) = 2.d0
    low(n+1:,1) = 6.d0
    high(:ns,1) = 4.d0
    high(ns+1:,1) = 8.d0
    DO mode=0,1
       adapt%difference = mode
       adapt%velocity_local_sound = .FALSE.
       CALL estimate_field_error(coordinates,cells,2,reconstruction_ref_el,low,high,error,global_error)
       IF (MAXVAL(ABS(error-1.d0))>1.d-11) ERROR STOP 'default velocity norm'
       adapt%velocity_local_sound = .TRUE.
       CALL estimate_field_error(coordinates,cells,2,reconstruction_ref_el,low,high,error,global_error)
       IF (MAXVAL(ABS(error-1.d0/SQRT([5.d0,9.d0])))>1.d-11) ERROR STOP 'local RMS sound speed'
       IF (ABS(global_error-1.d0)>1.d-11) ERROR STOP 'global RMS reconstruction error'
       CALL estimate_field_error(coordinates,cells,1,reconstruction_ref_el,low,high,error,global_error)
       expected_density = [0.5d0,0.25d0]
       IF (mode==1) expected_density = 2.d0/SQRT(40.d0)
       IF (MAXVAL(ABS(error-expected_density))>1.d-11) ERROR STOP 'density follows difference'
    END DO
  END SUBROUTINE check_velocity_normalization
END PROGRAM test_adaptivity_estimator

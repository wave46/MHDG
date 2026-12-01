MODULE adaptivity_general_module
    USE globals, ONLY: adapt, Mesh, uses_gradient_sizing, evaluator_gradient_estimator
    USE adaptivity_common_module, ONLY: adaptivity_console_output, calculate_h_map_elements, &
         combine_h_target_ind_est, gmsh_create_from_h_target, save_copy_new_mesh
    USE adaptivity_alignment_module, ONLY: checkpoint_vertex_shapes
    USE solver_status, ONLY: solver_status_t, solve_success, solve_retry, agree_solver_status
    USE adaptivity_indicator_module, ONLY: apply_indicator
    USE adaptivity_estimator_module, ONLY: apply_estimator

    IMPLICIT NONE
    PRIVATE

    PUBLIC :: adaptively_refine_mesh, calculate_mesh_targets

CONTAINS

    ! Prepare a candidate file; the caller installs it only after successful generation.
    SUBROUTINE adaptively_refine_mesh(mesh_name, count_adapt, order, status)
#ifdef PARALL
        USE Communications, only: gather_mesh, gather_elemental_values
        USE MPI_OMP, ONLY: MPIvar
#endif
        CHARACTER(1024), INTENT(IN) :: mesh_name
        INTEGER, INTENT(IN) :: count_adapt
        INTEGER, INTENT(IN) :: order
        TYPE(solver_status_t), INTENT(OUT) :: status
        REAL*8, ALLOCATABLE :: shape(:,:), gradient_width(:), estimator_targets(:)
        REAL*8 :: h_target_elements(SIZE(Mesh%T, 1))
#ifdef PARALL
        INTEGER, POINTER :: T_global(:, :), Tb_global(:,:)
        REAL*8, POINTER :: X_global(:,:)
        REAL*8, POINTER :: h_target_elements_global(:), estimator_targets_global(:)
        NULLIFY(T_global, h_target_elements_global, estimator_targets_global, X_global)
#endif
        status = solver_status_t()
        CALL adaptivity_console_output()
        IF ((adapt%align_mesh .OR. uses_gradient_sizing(adapt%evaluator)) .AND. Mesh%elemType/=0) THEN
            status = solver_status_t(solve_retry,0,'Gradient adaptivity requires triangular donor elements')
            RETURN
        ENDIF
        CALL calculate_mesh_targets(order,h_target_elements,shape,gradient_width,estimator_targets)

#ifdef PARALL
        CALL gather_mesh(Mesh,T_global,X_global,Tb_global)
        CALL gather_elemental_values(Mesh, h_target_elements, h_target_elements_global,allgather=.false.)
        IF (ALLOCATED(estimator_targets)) &
            CALL gather_elemental_values(Mesh,estimator_targets,estimator_targets_global,allgather=.false.)
        IF (MPIvar%glob_id .EQ. 0) THEN
            CALL gmsh_create_from_h_target(h_target_elements_global,X_global, T_global(:,:3), Tb_global, &
                 order, status, shape, gradient_width, estimator_targets_global)
#else
            CALL gmsh_create_from_h_target(h_target_elements,Mesh%X, Mesh%T(:,:3), Mesh%Tb, &
                 order, status, shape, gradient_width, estimator_targets)
#endif
            IF (status%outcome == solve_success) CALL save_copy_new_mesh(mesh_name, count_adapt)
#ifdef PARALL
        ENDIF
        CALL agree_solver_status(status)
#endif

#ifdef PARALL
        IF (ASSOCIATED(estimator_targets_global)) DEALLOCATE(estimator_targets_global)
        DEALLOCATE(Tb_global)
        IF (ASSOCIATED(T_global)) THEN
            DEALLOCATE(T_global)
            NULLIFY(T_global)
        ENDIF
        IF (ASSOCIATED(h_target_elements_global)) THEN
            DEALLOCATE(h_target_elements_global)
            NULLIFY(h_target_elements_global)
        ENDIF
        IF (ASSOCIATED(X_global)) THEN
            DEALLOCATE(X_global)
            NULLIFY(X_global)
        ENDIF
#endif
    ENDSUBROUTINE adaptively_refine_mesh

    ! Element targets are either the existing sizes or upper bounds on gradient widths.
    SUBROUTINE calculate_mesh_targets(order,element_targets,shape,gradient_width,estimator_targets)
        INTEGER, INTENT(IN) :: order
        REAL*8, INTENT(OUT) :: element_targets(:)
        REAL*8, ALLOCATABLE, INTENT(OUT) :: shape(:,:), gradient_width(:), estimator_targets(:)
        REAL*8, ALLOCATABLE :: inverse_length(:)
        REAL*8 :: current_length(Mesh%Nelems)

        IF (uses_gradient_sizing(adapt%evaluator)) THEN
            CALL checkpoint_vertex_shapes(shape,inverse_length)
            ALLOCATE(gradient_width(SIZE(inverse_length)),source=adapt%mesh_size_max)
            WHERE (inverse_length>0.d0) gradient_width = order*adapt%gradient_spacing_ratio/inverse_length
            IF (.NOT.adapt%align_mesh) DEALLOCATE(shape)
            ! Unmarked cells impose no upper bound on the gradient width.
            element_targets = adapt%mesh_size_max
            IF (adapt%shockcp_adapt==0 .AND. adapt%evaluator/=evaluator_gradient_estimator) RETURN
        ELSEIF (adapt%align_mesh) THEN
            CALL checkpoint_vertex_shapes(shape)
        ENDIF

        CALL measure_donor_elements(current_length,shape)
        IF (ALLOCATED(gradient_width)) THEN
            IF (adapt%evaluator==evaluator_gradient_estimator) THEN
                ALLOCATE(estimator_targets(Mesh%Nelems))
                CALL apply_estimator(current_length,order,estimator_targets)
            ENDIF
            IF (adapt%shockcp_adapt>0) THEN
                CALL apply_indicator(current_length,element_targets)
                WHERE (element_targets>=current_length) element_targets = adapt%mesh_size_max
            ENDIF
        ELSE
            CALL evaluate_adaptivity(current_length,order,element_targets)
        ENDIF
    END SUBROUTINE calculate_mesh_targets

    SUBROUTINE measure_donor_elements(length,shape)
        REAL*8, INTENT(OUT) :: length(:)
        REAL*8, OPTIONAL, INTENT(IN) :: shape(:,:)
#ifdef PARALL
        IF (PRESENT(shape)) THEN
            CALL calculate_h_map_elements(Mesh%X,Mesh%T(:,1:3),length,shape(:,Mesh%loc2glob_nodes))
        ELSE
            CALL calculate_h_map_elements(Mesh%X,Mesh%T(:,1:3),length)
        ENDIF
#else
        CALL calculate_h_map_elements(Mesh%X,Mesh%T(:,1:3),length,shape)
#endif
    END SUBROUTINE measure_donor_elements

    SUBROUTINE evaluate_adaptivity(h_map_elements, order, h_target_elements)
        REAL*8, INTENT(IN) :: h_map_elements(:)
        INTEGER, INTENT(IN) :: order
        REAL*8              :: h_target_elements_ind(SIZE(h_map_elements))
        REAL*8              :: h_target_elements_est(SIZE(h_map_elements))
        REAL*8, INTENT(INOUT) :: h_target_elements(:)
  
        IF (adapt%evaluator .EQ. 0) THEN
            CALL apply_estimator(h_map_elements, order, h_target_elements_est)
            CALL apply_indicator(h_map_elements, h_target_elements_ind)
            CALL combine_h_target_ind_est(h_map_elements,h_target_elements_est, h_target_elements_ind, h_target_elements)
        ELSEIF (adapt%evaluator .EQ. 1) THEN
            CALL apply_indicator(h_map_elements, h_target_elements_ind)
            h_target_elements = h_target_elements_ind
        ELSEIF (adapt%evaluator .EQ. 2) THEN
            CALL apply_estimator(h_map_elements, order, h_target_elements_est)
            h_target_elements = h_target_elements_est
        ENDIF
     ENDSUBROUTINE evaluate_adaptivity

END MODULE adaptivity_general_module

!************************************************************
! project: MHDG
! file: inout.f90
! date: 06/09/2016
! Module for schock capturing adaptivity
!************************************************************

MODULE adaptivity_indicator_module
  USE globals
  USE reference_element
  USE gmsh
  USE adaptivity_common_module
  USE MPI_OMP
  IMPLICIT NONE

CONTAINS

  SUBROUTINE apply_indicator(h_map_elements,h_target_elements)
      REAL*8, INTENT(IN)    :: h_map_elements(:)
      REAL*8, INTENT(INOUT)   :: h_target_elements(:)
      REAL*8                :: eps_element(SIZE(Mesh%T,1))

      CALL find_oscillations_elements(eps_element)

      CALL refine_h_map(h_map_elements,eps_element,h_target_elements)
      
   ENDSUBROUTINE apply_indicator
     

  SUBROUTINE find_oscillations_elements(eps_element,oscillations)
   REAL*8, INTENT(OUT)           :: eps_element(:)
   REAL*8, INTENT(OUT), OPTIONAL :: oscillations(:)

   CALL prepare_nodal_to_modal(refElPol)
   CALL find_coeff_shock_capturing_adapt(adapt%thr_ind, eps_element, refElPol%nodal_to_modal, oscillations)
   END SUBROUTINE find_oscillations_elements

   SUBROUTINE refine_h_map(h_map_elements, eps_element,h_target_elements)
      REAL*8, INTENT(IN) :: h_map_elements(:)
      REAL*8, INTENT(IN)    :: eps_element(:)
      REAL*8, INTENT(INOUT)   :: h_target_elements(:)
      LOGICAL :: marked(SIZE(eps_element))
      INTEGER :: cell, corner
      INTEGER :: counts(2)
#ifdef PARALL
      INTEGER :: local_counts(2), ierr
#endif

      SELECT CASE (adapt%shockcp_adapt)
      CASE (1)
         marked = eps_element > 1.e-10
      CASE (2)
         marked = .FALSE.
         DO cell=1,SIZE(marked)
            DO corner=1,refElPol%Nvertices
               ASSOCIATE (neighbors => Mesh%N(Mesh%Tlin(cell,corner),:))
                  marked(cell) = ANY(eps_element(PACK(neighbors,neighbors/=0)) > 1.e-10)
               END ASSOCIATE
               IF (marked(cell)) EXIT
            END DO
         END DO
      CASE DEFAULT
         ERROR STOP 'Unknown oscillation refinement mode'
      END SELECT
      h_target_elements = MERGE(0.5d0*h_map_elements,h_map_elements,marked)

#ifdef PARALL
      local_counts = [COUNT(marked .AND. Mesh%ghostElems==0), COUNT(Mesh%ghostElems==0)]
      CALL MPI_Reduce(local_counts,counts,2,MPI_INTEGER,MPI_SUM,0,MPI_COMM_WORLD,ierr)
#else
      counts = [COUNT(marked),SIZE(marked)]
#endif
      IF (MPIvar%glob_id == 0) WRITE(*,'(A,F6.2,A)') "Percentage of refined elements on previous mesh by indicator: ", &
           100.d0*counts(1)/counts(2),"%"
  END SUBROUTINE refine_h_map

  SUBROUTINE compute_error_oscillations(oscillations, max_osc, n_osc, ir, ir_check, Mesh_prec, checkpoint_allowed)
    REAL*8, ALLOCATABLE, INTENT(INOUT) :: oscillations(:)
    REAL*8, INTENT(OUT)               :: max_osc
    INTEGER, INTENT(IN)               :: ir
    INTEGER, INTENT(OUT)              :: n_osc
    INTEGER, INTENT(INOUT)            :: ir_check ! Retain the previous iteration when no checkpoint is accepted.
    TYPE(Mesh_type), INTENT(INOUT)    :: Mesh_prec
    LOGICAL, OPTIONAL, INTENT(IN)    :: checkpoint_allowed
    LOGICAL                         :: allow_checkpoint
    INTEGER                         :: cell
#ifdef PARALL
    INTEGER                           :: ierr
#endif

    IF (utils%timing) THEN
       CALL cpu_TIME(timing%tps1)
       CALL system_CLOCK(timing%cks1, timing%clock_rate1)
    END IF

    IF(.NOT. ALLOCATED(oscillations)) THEN
       ALLOCATE(oscillations(Mesh%Nelems))
    ELSEIF(SIZE(oscillations) .NE. Mesh%Nelems) THEN
       DEALLOCATE(oscillations)
       ALLOCATE(oscillations(Mesh%Nelems))
    ENDIF

    CALL check_oscillations(oscillations)

    max_osc = -HUGE(max_osc)
    n_osc = 0
    DO cell = 1, SIZE(oscillations)
#ifdef PARALL
       IF (Mesh%ghostElems(cell) /= 0) CYCLE
#endif
       max_osc = MAX(max_osc, oscillations(cell))
       IF (oscillations(cell) > -100.d0 .AND. oscillations(cell) < 0.d0) n_osc = n_osc + 1
    END DO

#ifdef PARALL
    CALL MPI_Allreduce(MPI_IN_PLACE, max_osc, 1, MPI_REAL8, MPI_MAX, MPI_COMM_WORLD, ierr)
    CALL MPI_Allreduce(MPI_IN_PLACE, n_osc, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD, ierr)
#endif

    IF(MPIvar%glob_id .EQ. 0) THEN
       WRITE(*,*) "MAX ERROR OSCILLATION:       ", max_osc
       WRITE(*,*) "NUMBER OF OSCILLATIONS:      ", n_osc
    ENDIF

    allow_checkpoint = .TRUE.
    IF (PRESENT(checkpoint_allowed)) allow_checkpoint = checkpoint_allowed
    IF(max_osc .LE. adapt%osc_check .AND. allow_checkpoint) THEN
       IF(SIZE(sol%u_conv) .NE. SIZE(sol%u)) THEN
          DEALLOCATE(sol%u_conv)
          DEALLOCATE(sol%q_conv)
          ALLOCATE(sol%u_conv(SIZE(sol%u)))
          ALLOCATE(sol%q_conv(SIZE(sol%q)))
       ENDIF
       sol%u_conv = sol%u
       sol%q_conv = sol%q
       ir_check = ir
       CALL free_mesh_loc(Mesh_prec)
       CALL deep_copy_mesh_struct(Mesh, Mesh_prec)
    ENDIF



    IF (utils%timing) THEN
       CALL cpu_TIME(timing%tpe1)
       CALL system_CLOCK(timing%cke1, timing%clock_rate1)
       timing%runtadapt = timing%runtadapt + (timing%cke1-timing%cks1)/REAL(timing%clock_rate1)
       timing%cputadapt = timing%cputadapt + timing%tpe1-timing%tps1
    END IF

  ENDSUBROUTINE compute_error_oscillations

  SUBROUTINE check_oscillations(oscillations)

    REAL*8, OPTIONAL, INTENT(OUT)                       :: oscillations(:)
    REAL*8                                              :: eps_elem(Mesh%Nelems)

    CALL find_oscillations_elements(eps_elem, oscillations)

  ENDSUBROUTINE check_oscillations

  SUBROUTINE find_coeff_shock_capturing_adapt(thresh, eps, invV, oscillations)
    REAL*8, INTENT(IN)            :: thresh
    REAL*8, INTENT(OUT)           :: eps(:)
    REAL*8, OPTIONAL, INTENT(OUT) :: oscillations(:)
    REAL*8, INTENT(IN)            :: invV(refElPol%Nnodes2D, refElPol%Nnodes2D)
#ifdef TOR3D
    REAL*8, POINTER :: u(:,:,:,:,:), q(:,:,:,:,:,:)
    REAL*8 :: plane_eps(SIZE(eps)), plane_scores(SIZE(eps))
    INTEGER :: sector, plane, pol_nodes, tor_nodes, cells, ndim, plane_values

    pol_nodes = refElPol%Nnodes2D
    tor_nodes = refElTor%Nnodes1D
    cells = Mesh%Nelems
    ndim = Mesh%ndim+1
    plane_values = phys%neq*pol_nodes*cells
    u(1:phys%neq,1:pol_nodes,1:tor_nodes,1:cells,1:numer%ntor) => sol%u
    q(1:ndim,1:phys%neq,1:pol_nodes,1:tor_nodes,1:cells,1:numer%ntor) => sol%q
    eps = 0.d0
    IF (PRESENT(oscillations)) oscillations = -100.d0
    DO sector = 1, numer%ntor
       DO plane = 1, tor_nodes
          CALL mark_poloidal_plane(thresh, invV, ndim, &
               RESHAPE(u(:,:,plane,:,sector), [plane_values]), &
               RESHAPE(q(:,:,:,plane,:,sector), [ndim*plane_values]), plane_eps, plane_scores)
          eps = MAX(eps,plane_eps)
          IF (PRESENT(oscillations)) oscillations = MAX(oscillations,plane_scores)
       ENDDO
    ENDDO
#else
    CALL mark_poloidal_plane(thresh,invV,Mesh%ndim,sol%u,sol%q,eps,oscillations)
#endif
  END SUBROUTINE find_coeff_shock_capturing_adapt

  SUBROUTINE mark_poloidal_plane(thresh, invV, Ndim, u, q, eps, oscillations)
    USE physics, ONLY: cons2phys, cons2phys_gradients
    INTEGER, INTENT(IN) :: Ndim
    REAL*8, INTENT(IN) :: thresh, invV(:,:), u(:), q(:)
    REAL*8, INTENT(OUT) :: eps(:)
    REAL*8, OPTIONAL, INTENT(OUT) :: oscillations(:)
    INTEGER*4                     :: Neq, Nel, Np, Npm1, i, j, counter1, first_u, first_q, start, ending
    REAL*8                        :: modal_energy, score, s0
    REAL*8, ALLOCATABLE           :: up(:, :),grad_mag(:, :), udet(:)
    REAL*8, ALLOCATABLE           :: um(:, :)
    REAL*8, PARAMETER             :: tol = 1e-12
    REAL*8                        :: grad(Ndim,phys%npv)

    Neq = phys%Neq
    Nel = Mesh%Nelems
    Np = refElPol%Nnodes2D

    eps = 0
    IF (PRESENT(oscillations)) oscillations = -100.d0

    ALLOCATE (up(Mesh%Nelems*refElPol%Nnodes2D, phys%npv))
    ALLOCATE (udet(Mesh%Nelems*refElPol%Nnodes2D))
    ALLOCATE (um(refElPol%Nnodes2D, Mesh%Nelems))
    Npm1 = refElPol%Ndeg*(refElPol%Ndeg + 1)/2
    s0 = LOG10(1./refElPol%Ndeg**4)

    CALL cons2phys(TRANSPOSE(RESHAPE(u, (/neq, Nel*Np/))), up)

    IF(adapt%quant_ind .EQ. 1) THEN
       start = 1
       ending = 1
    ELSEIF(adapt%quant_ind .EQ. 2) THEN
       start = 2
       ending = 2
    ELSEIF(adapt%quant_ind .EQ. 3) THEN
       start = 1
       ending = 2
    ELSE
       WRITE(*,*) "quant_ind not valid, must be between 0 and 3. STOP"
       STOP
    ENDIF


    IF (ending == 2) THEN
       ALLOCATE(grad_mag(Nel*Np,SIZE(adapt%n_quant_ind)))
       DO i=1,Nel*Np
          first_u = (i-1)*Neq
          first_q = first_u*Ndim
          CALL cons2phys_gradients(u(first_u+1:first_u+Neq),up(i,:), &
               RESHAPE(q(first_q+1:first_q+Ndim*Neq),[Ndim,Neq]),grad)
          DO j=1,SIZE(adapt%n_quant_ind)
             grad_mag(i,j) = NORM2(grad(:,adapt%n_quant_ind(j)))
          END DO
       END DO
    END IF

    DO counter1 = start,ending
       DO j = 1, SIZE(adapt%n_quant_ind,1)

          IF(counter1 .EQ. 1) THEN
             udet = up(:,adapt%n_quant_ind(j))
          ELSE
             udet = grad_mag(:,j)
          ENDIF


          ! Convert solution into modal expansion
          um = MATMUL(invV, RESHAPE(udet, [Np,Nel]))
          DO i = 1, Nel
             modal_energy = SUM(um(:,i)**2)
             IF (modal_energy < thresh) CYCLE
             score = LOG10(tol + SUM(um(Npm1+1:,i)**2)/(modal_energy + tol))
             IF (score > s0) THEN
                eps(i) = 1
                IF (PRESENT(oscillations)) oscillations(i) = MAX(oscillations(i),score)
             END IF
          END DO
       ENDDO
    ENDDO

    DEALLOCATE (up, udet, um)
  END SUBROUTINE mark_poloidal_plane

ENDMODULE adaptivity_indicator_module

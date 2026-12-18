MODULE hdg_residual_module
  USE globals, ONLY: Mesh,phys,refElPol,elMat,sol,utils,numer,switch
#ifdef TOR3D
  USE globals, ONLY: refElTor
  USE LinearAlgebra, ONLY: col,tensorProduct
#endif
  USE types, ONLY: Elmat_type,Sol_type
  USE LinearAlgebra, ONLY: invert_matrix
  USE solver_status, ONLY: finite_solver_values
  USE MPI_OMP, ONLY: MPIvar
#ifdef PARALL
  USE mpi
#endif
  IMPLICIT NONE
  PRIVATE
  PUBLIC :: hdg_residual_t,hdg_residual_norms_t,hdg_residual_monitor_t,hdg_residual
  PUBLIC :: evaluate_element_residual,evaluate_hdg_residual

  TYPE hdg_residual_t
    REAL*8, ALLOCATABLE :: u(:,:),q(:,:),trace(:,:)
    REAL*8 :: evaluation_seconds=0.d0
  END TYPE hdg_residual_t

  TYPE hdg_residual_norms_t
    REAL*8, ALLOCATABLE :: rms(:,:),local_max(:,:)
    REAL*8 :: total_rms=0.d0,relative=1.d0,initial=0.d0,target=0.d0
    REAL*8 :: evaluation_seconds=0.d0
    REAL*8 :: measures(3)=0.d0
  END TYPE hdg_residual_norms_t

  TYPE hdg_residual_monitor_t
    PRIVATE
    INTEGER :: report_mode=0,samples=0  ! samples on the current mesh
    LOGICAL :: has_solve_reference=.FALSE.
    TYPE(hdg_residual_norms_t) :: norms
    REAL*8, ALLOCATABLE :: volume_weights(:,:),face_inverse_mass(:,:,:),face_measure(:)
#ifdef TOR3D
    REAL*8, ALLOCATABLE :: cap_inverse_mass(:,:,:),cap_measure(:)
#endif
  CONTAINS
    PROCEDURE :: configure => configure_residual
    PROCEDURE :: get_mode => residual_report_mode
    PROCEDURE :: begin_solve => begin_residual_solve
    PROCEDURE :: invalidate_mesh => invalidate_residual_mesh
    PROCEDURE :: evaluate => evaluate_residual_monitor
    PROCEDURE :: measure => measure_residual
    PROCEDURE :: converged => residual_converged
    PROCEDURE :: report => report_residual
    PROCEDURE, PRIVATE :: prepare_geometry => prepare_residual_geometry
  END TYPE hdg_residual_monitor_t

  TYPE(hdg_residual_monitor_t) :: hdg_residual

CONTAINS

  PURE SUBROUTINE evaluate_element_residual(matrices,state,element,trace_local,trace_global,ru,rq,rtrace)
    TYPE(Elmat_type), INTENT(IN) :: matrices
    TYPE(Sol_type), INTENT(IN) :: state
    INTEGER, INTENT(IN) :: element
    REAL*8, INTENT(IN) :: trace_local(:),trace_global(:)
    REAL*8, INTENT(OUT) :: ru(:),rq(:),rtrace(:)
    INTEGER :: nv,nq,offset_u,offset_q

    nv=SIZE(matrices%Auu,1);nq=SIZE(matrices%Aqu,1)
    offset_u=(element-1)*nv;offset_q=(element-1)*nq
    ASSOCIATE(u=>state%u(offset_u+1:offset_u+nv),q=>state%q(offset_q+1:offset_q+nq))
      ru=MATMUL(matrices%Auu(:,:,element),u)+MATMUL(matrices%Auq(:,:,element),q)+ &
           MATMUL(matrices%Aul(:,:,element),trace_local)+matrices%Aul_dir(:,element)-matrices%S(:,element)
      ! iAqq already converts the gradient load to a gradient-value residual.
      rq=q+MATMUL(matrices%iAqq(:,:,element),MATMUL(matrices%Aqu(:,:,element),u)+ &
           MATMUL(matrices%Aql(:,:,element),trace_local)+matrices%Aql_dir(:,element))
      rtrace=MATMUL(matrices%Alu(:,:,element),u)+MATMUL(matrices%Alq(:,:,element),q)+ &
           MATMUL(matrices%All(:,:,element),trace_global)-matrices%fh(:,element)
    END ASSOCIATE
  END SUBROUTINE evaluate_element_residual

  SUBROUTINE evaluate_hdg_residual(residual)
    TYPE(hdg_residual_t), INTENT(OUT) :: residual
    INTEGER :: nv,nq,neq
#ifndef TOR3D
    INTEGER :: block,nf,e,f,face,offset
    INTEGER :: permutation(Mesh%Nnodesperface*phys%neq)
    REAL*8 :: trace_local(refElPol%Nfaces*Mesh%Nnodesperface*phys%neq)
    REAL*8 :: trace_global(SIZE(trace_local))
#endif
    INTEGER(KIND=8) :: clock_start,clock_end,clock_rate
    LOGICAL :: measure_timing

    measure_timing=utils%timing
    clock_start=0
    clock_rate=0
    IF(measure_timing)CALL SYSTEM_CLOCK(clock_start,clock_rate)
    neq=phys%neq
#ifdef TOR3D
    nv=neq*refElTor%Nnodes3D
    nq=3*nv
    ALLOCATE(residual%u(nv,Mesh%Nelems*numer%ntor),residual%q(nq,Mesh%Nelems*numer%ntor), &
         residual%trace(SIZE(elMat%fh,1),Mesh%Nelems*numer%ntor))
    CALL evaluate_prism_residuals(residual)
#else
    nv=neq*Mesh%Nnodesperelem;nq=Mesh%Ndim*nv
    block=neq*Mesh%Nnodesperface;nf=refElPol%Nfaces*block
    ALLOCATE(residual%u(nv,Mesh%Nelems),residual%q(nq,Mesh%Nelems),residual%trace(nf,Mesh%Nelems))
    permutation=reversed_face_nodes(Mesh%Nnodesperface,neq)
    !$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(e,f,face,offset,trace_local,trace_global)
    DO e=1,Mesh%Nelems
      DO f=1,refElPol%Nfaces
        face=Mesh%F(e,f);offset=(f-1)*block
        ! Prescribed states are already carried by Aul_dir/Aql_dir, not unknown columns.
        trace_global(offset+1:offset+block)=0.d0
        IF(.NOT.Mesh%Fdir(e,f)) &
             trace_global(offset+1:offset+block)=sol%u_tilde((face-1)*block+1:face*block)
        trace_local(offset+1:offset+block)=trace_global(offset+1:offset+block)
        IF(Mesh%flipface(e,f))trace_local(offset+1:offset+block)=trace_global(offset+permutation)
      ENDDO
      CALL evaluate_element_residual(elMat,sol,e,trace_local,trace_global, &
           ru=residual%u(:,e),rq=residual%q(:,e),rtrace=residual%trace(:,e))
    ENDDO
    !$OMP END PARALLEL DO
#endif
    IF(clock_rate>0)THEN
      CALL SYSTEM_CLOCK(clock_end)
      residual%evaluation_seconds=REAL(clock_end-clock_start,8)/REAL(clock_rate,8)
    ENDIF
  END SUBROUTINE evaluate_hdg_residual

#ifdef TOR3D
  SUBROUTINE evaluate_prism_residuals(residual)
    TYPE(hdg_residual_t), INTENT(INOUT) :: residual
    INTEGER :: cap_block,lateral_block,layer_stride,ntrace,element,layer,prism,face,offset,first,last,k
    INTEGER :: permutation(refElPol%Nnodes1D*phys%neq)
    REAL*8 :: trace_local(SIZE(elMat%fh,1)),trace_global(SIZE(elMat%fh,1))

    cap_block=phys%neq*refElPol%Nnodes2D
    lateral_block=phys%neq*refElTor%Nfl
    layer_stride=Mesh%Nelems*cap_block+Mesh%ukf*lateral_block
    ntrace=SIZE(trace_global)
    permutation=reversed_face_nodes(refElPol%Nnodes1D,phys%neq)
    !$OMP PARALLEL DO COLLAPSE(2) PRIVATE(prism,face,offset,first,last,k,trace_local,trace_global) SCHEDULE(STATIC)
    DO layer=1,numer%ntor
      DO element=1,Mesh%Nelems
        prism=(layer-1)*Mesh%Nelems+element
        first=(layer-1)*layer_stride+(element-1)*cap_block
        last=MODULO(layer,numer%ntor)*layer_stride+(element-1)*cap_block
        trace_global(:cap_block)=sol%u_tilde(first+1:first+cap_block)
        trace_global(ntrace-cap_block+1:)=sol%u_tilde(last+1:last+cap_block)
        trace_local(:cap_block)=trace_global(:cap_block)
        trace_local(ntrace-cap_block+1:)=trace_global(ntrace-cap_block+1:)
        DO face=1,refElPol%Nfaces
          offset=cap_block+(face-1)*lateral_block
          trace_global(offset+1:offset+lateral_block)=0.d0
          IF(.NOT.Mesh%Fdir(element,face))THEN
            first=(layer-1)*layer_stride+Mesh%Nelems*cap_block+(Mesh%F(element,face)-1)*lateral_block
            trace_global(offset+1:offset+lateral_block)=sol%u_tilde(first+1:first+lateral_block)
          ENDIF
          trace_local(offset+1:offset+lateral_block)=trace_global(offset+1:offset+lateral_block)
          IF(Mesh%flipface(element,face))THEN
            ! Reverse poloidal nodes independently at each toroidal node.
            DO k=0,refElTor%Nnodes1d-1
              first=offset+k*refElPol%Nnodes1D*phys%neq
              last=first+refElPol%Nnodes1D*phys%neq
              trace_local(first+1:last)=trace_global(first+permutation)
            ENDDO
          ENDIF
        ENDDO
        CALL evaluate_element_residual(elMat,sol,prism,trace_local,trace_global, &
             residual%u(:,prism),residual%q(:,prism),residual%trace(:,prism))
      ENDDO
    ENDDO
    !$OMP END PARALLEL DO
  END SUBROUTINE evaluate_prism_residuals
#endif

  PURE FUNCTION reversed_face_nodes(nodes,neq) RESULT(permutation)
    INTEGER, INTENT(IN) :: nodes,neq
    INTEGER :: permutation(nodes*neq)
    INTEGER :: k,j
    DO k=1,nodes
      DO j=1,neq
        permutation((k-1)*neq+j)=(nodes-k)*neq+j
      ENDDO
    ENDDO
  END FUNCTION reversed_face_nodes

  SUBROUTINE configure_residual(this,mode)
    CLASS(hdg_residual_monitor_t), INTENT(INOUT) :: this
    CHARACTER(*), INTENT(IN) :: mode
    SELECT CASE(TRIM(ADJUSTL(mode)))
    CASE('off')
      this%report_mode=0
    CASE('summary')
      this%report_mode=1
    CASE('equations')
      this%report_mode=2
    CASE DEFAULT
      ERROR STOP 'residual_diagnostics_mode must be off, summary or equations'
    END SELECT
    CALL this%begin_solve()
  END SUBROUTINE configure_residual

  FUNCTION residual_report_mode(this) RESULT(mode)
    CLASS(hdg_residual_monitor_t), INTENT(IN) :: this
    CHARACTER(16) :: mode
    SELECT CASE(this%report_mode)
    CASE(0)
      mode='off'
    CASE(1)
      mode='summary'
    CASE(2)
      mode='equations'
    END SELECT
  END FUNCTION residual_report_mode

  SUBROUTINE begin_residual_solve(this)
    CLASS(hdg_residual_monitor_t), INTENT(INOUT) :: this
    ! New nonlinear problem: retain masses, discard its preceding history.
    this%has_solve_reference=.FALSE.
    this%samples=0
    this%norms=hdg_residual_norms_t()
  END SUBROUTINE begin_residual_solve

  SUBROUTINE invalidate_residual_mesh(this)
    CLASS(hdg_residual_monitor_t), INTENT(INOUT) :: this
    ! Mesh matrices are being rebuilt: their quadrature cache is stale too.
    IF(ALLOCATED(this%volume_weights)) &
         DEALLOCATE(this%volume_weights,this%face_inverse_mass,this%face_measure)
#ifdef TOR3D
    IF(ALLOCATED(this%cap_measure))DEALLOCATE(this%cap_inverse_mass,this%cap_measure)
#endif
    ! A remesh invalidates the last measurement but keeps the solve's initial RMS.
    this%samples=0
  END SUBROUTINE invalidate_residual_mesh

  SUBROUTINE evaluate_residual_monitor(this,assembled_residual)
    CLASS(hdg_residual_monitor_t), INTENT(INOUT) :: this
    TYPE(hdg_residual_t), OPTIONAL, INTENT(IN) :: assembled_residual
    TYPE(hdg_residual_t) :: residual
    IF(this%report_mode==0.AND.TRIM(numer%newton_convergence)=='update')RETURN
    IF(PRESENT(assembled_residual))THEN
      CALL this%measure(assembled_residual)
    ELSE
      CALL evaluate_hdg_residual(residual)
      CALL this%measure(residual)
    ENDIF
  END SUBROUTINE evaluate_residual_monitor

  SUBROUTINE measure_residual(this,residual,norms)
    CLASS(hdg_residual_monitor_t), INTENT(INOUT) :: this
    TYPE(hdg_residual_t), INTENT(IN) :: residual
    TYPE(hdg_residual_norms_t), OPTIONAL, INTENT(OUT) :: norms
    REAL*8 :: initial
    TYPE(hdg_residual_norms_t) :: measured
    initial=this%norms%initial
    CALL compute_residual_norms(this,residual,measured)
    this%norms=measured
    IF(.NOT.this%has_solve_reference)THEN
      initial=this%norms%total_rms
      this%has_solve_reference=.TRUE.
    ENDIF
    this%samples=this%samples+1
    this%norms%initial=initial
    this%norms%relative=0.d0
    IF(initial>0.d0)THEN
      this%norms%relative=this%norms%total_rms/initial
    ELSEIF(this%norms%total_rms>0.d0)THEN
      this%norms%relative=HUGE(1.d0)
    ENDIF
    this%norms%target=numer%residual_atol+numer%residual_rtol*initial
    IF(PRESENT(norms))norms=this%norms
  END SUBROUTINE measure_residual

  LOGICAL FUNCTION residual_converged(this,update_error)
    CLASS(hdg_residual_monitor_t), INTENT(IN) :: this
    REAL*8, INTENT(IN) :: update_error
    residual_converged=.FALSE.
    IF(TRIM(numer%newton_convergence)=='update'.OR.this%samples==0)RETURN
    IF(.NOT.finite_solver_values([this%norms%total_rms,this%norms%initial]))RETURN
    residual_converged=this%norms%total_rms<=this%norms%target
    IF(TRIM(numer%newton_convergence)=='both') &
         residual_converged=residual_converged.AND.this%samples>1.AND.update_error<numer%tNR
  END FUNCTION residual_converged

  SUBROUTINE report_residual(this,output_unit)
    CLASS(hdg_residual_monitor_t), INTENT(IN) :: this
    INTEGER, OPTIONAL, INTENT(IN) :: output_unit
    IF(this%report_mode==0.OR.this%samples==0)RETURN
    CALL print_residual_norms(this%norms,this%report_mode==2,output_unit)
  END SUBROUTINE report_residual

  SUBROUTINE prepare_residual_geometry(this)
    CLASS(hdg_residual_monitor_t), INTENT(INOUT) :: this
    INTEGER :: e,f,face,nfp,nface_nodes,nvolume_points
    REAL*8 :: x(Mesh%Nnodesperelem,2),dx(refElPol%Ngauss2d,2),dy(refElPol%Ngauss2d,2)
    REAL*8 :: xf(Mesh%Nnodesperface,2),tangent(refElPol%Ngauss1d,2)
    REAL*8 :: weights(refElPol%Ngauss1d),poloidal_weights(refElPol%Ngauss2d)
#ifdef TOR3D
    REAL*8 :: toroidal_weights(refElTor%Ngauss1d)
#endif
    LOGICAL :: seen(Mesh%Nfaces)

    IF(ALLOCATED(this%volume_weights))RETURN
    nfp=Mesh%Nnodesperface
    nface_nodes=nfp
    nvolume_points=refElPol%Ngauss2d
#ifdef TOR3D
    nface_nodes=refElTor%Nfl
    nvolume_points=SIZE(refElTor%N3D,1)
    toroidal_weights=refElTor%gauss_weights1D*(0.5d0*numer%tmax/numer%ntor)
    ALLOCATE(this%cap_inverse_mass(refElPol%Nnodes2D,refElPol%Nnodes2D,Mesh%Nelems), &
         this%cap_measure(Mesh%Nelems))
#endif
    ALLOCATE(this%volume_weights(nvolume_points,Mesh%Nelems), &
         this%face_inverse_mass(nface_nodes,nface_nodes,Mesh%Nfaces),this%face_measure(Mesh%Nfaces))
    this%volume_weights=0.d0;this%face_inverse_mass=0.d0;this%face_measure=0.d0;seen=.FALSE.
    DO e=1,Mesh%Nelems
#ifdef PARALL
      IF(Mesh%ghostElems(e)==0)THEN
#endif
        x=Mesh%X(Mesh%T(e,:),:)
        dx=MATMUL(refElPol%Nxi2D,x);dy=MATMUL(refElPol%Neta2D,x)
        poloidal_weights=refElPol%gauss_weights2D*(dx(:,1)*dy(:,2)-dx(:,2)*dy(:,1))
#ifdef TOR3D
        ! Caps have a poloidal area element with no toroidal metric factor.
        CALL inverse_face_mass(refElPol%N2D,poloidal_weights,this%cap_inverse_mass(:,:,e),this%cap_measure(e))
#endif
        IF(switch%axisym)poloidal_weights=poloidal_weights*MATMUL(refElPol%N2D,x(:,1))
#ifdef TOR3D
        this%volume_weights(:,e)=col(tensorProduct(poloidal_weights,toroidal_weights))
#else
        this%volume_weights(:,e)=poloidal_weights
#endif
        IF(SUM(this%volume_weights(:,e))<=0.d0)ERROR STOP 'Nonpositive residual volume measure'
#ifdef PARALL
      ENDIF
#endif
      DO f=1,refElPol%Nfaces
        IF(Mesh%Fdir(e,f))CYCLE
        face=Mesh%F(e,f)
#ifdef PARALL
        IF(Mesh%ghostFaces(face)/=0)CYCLE
#endif
        IF(seen(face))CYCLE
        seen(face)=.TRUE.
        xf=Mesh%X(Mesh%T(e,refElPol%face_nodes(f,:)),:)
        IF(Mesh%flipface(e,f))xf=xf(nfp:1:-1,:)
        tangent=MATMUL(refElPol%Nxi1D,xf)
        weights=refElPol%gauss_weights1D*SQRT(SUM(tangent**2,DIM=2))
        IF(switch%axisym)weights=weights*MATMUL(refElPol%N1D,xf(:,1))
#ifdef TOR3D
        CALL inverse_face_mass(refElTor%sFTF,col(tensorProduct(weights,toroidal_weights)), &
             this%face_inverse_mass(:,:,face),this%face_measure(face))
#else
        CALL inverse_face_mass(refElPol%N1D,weights,this%face_inverse_mass(:,:,face),this%face_measure(face))
#endif
      ENDDO
    ENDDO
  END SUBROUTINE prepare_residual_geometry

  SUBROUTINE inverse_face_mass(shape,weights,inverse_mass,measure)
    REAL*8, INTENT(IN) :: shape(:,:),weights(:)
    REAL*8, INTENT(OUT) :: inverse_mass(:,:),measure
    REAL*8 :: mass(SIZE(inverse_mass,1),SIZE(inverse_mass,2))
    INTEGER :: g,nodes

    nodes=SIZE(shape,2)
    measure=SUM(weights)
    IF(measure<=0.d0)ERROR STOP 'Nonpositive residual face measure'
    mass=0.d0
    DO g=1,SIZE(weights)
      mass=mass+weights(g)*SPREAD(shape(g,:),2,nodes)*SPREAD(shape(g,:),1,nodes)
    ENDDO
    CALL invert_matrix(mass,inverse_mass)
  END SUBROUTINE inverse_face_mass

  SUBROUTINE compute_residual_norms(this,residual,norms)
    CLASS(hdg_residual_monitor_t), INTENT(INOUT) :: this
    TYPE(hdg_residual_t), INTENT(IN) :: residual
    TYPE(hdg_residual_norms_t), INTENT(OUT) :: norms
    REAL*8 :: sums(3,phys%neq),peak(3,phys%neq),local_squared(2),measure
#ifdef TOR3D
    REAL*8 :: gradient(SIZE(refElTor%N3D,1)),r(refElTor%Nnodes3D)
#else
    REAL*8 :: gradient(refElPol%Ngauss2d),r(Mesh%Nnodesperelem)
    REAL*8, ALLOCATABLE :: face_sum(:,:)
    INTEGER :: block,face
#endif
    REAL*8 :: inverse_mass(SIZE(r),SIZE(r))
    INTEGER :: e,element,j,k,nv,nq,neq,ndim,active_blocks
#ifdef PARALL
    INTEGER :: ierr
#endif
    INTEGER :: mass_indices(SIZE(r))
    INTEGER(KIND=8) :: clock_start,clock_end,clock_rate
    LOGICAL :: owned,measure_timing

    measure_timing=utils%timing
    clock_start=0
    clock_rate=0
    IF(measure_timing)CALL SYSTEM_CLOCK(clock_start,clock_rate)
    CALL this%prepare_geometry()
    neq=phys%neq
    nv=SIZE(residual%u,1);nq=SIZE(residual%q,1)
    ndim=nq/nv
    mass_indices=[(1+(k-1)*neq*ndim,k=1,SIZE(r))]
    ALLOCATE(norms%rms(3,neq),norms%local_max(3,neq))
    sums=0.d0;peak=0.d0
#ifndef TOR3D
    block=neq*Mesh%Nnodesperface
    ALLOCATE(face_sum(block,Mesh%Nfaces))
    face_sum=0.d0
#endif
    DO e=1,SIZE(residual%u,2)
      element=e
#ifdef TOR3D
      element=MODULO(e-1,Mesh%Nelems)+1
#endif
      owned=.TRUE.
#ifdef PARALL
      owned=Mesh%ghostElems(element)==0
#endif
      IF(owned)THEN
        measure=SUM(this%volume_weights(:,element))
        norms%measures(1:2)=norms%measures(1:2)+measure
        ! iAqq repeats the same scalar inverse mass for each equation/direction.
        inverse_mass=elMat%iAqq(mass_indices,mass_indices,e)
        DO j=1,neq
          r=residual%u(j:nv:neq,e)
          local_squared(1)=DOT_PRODUCT(r,MATMUL(inverse_mass,r))
          local_squared(2)=0.d0
          DO k=1,ndim
#ifdef TOR3D
            gradient=MATMUL(refElTor%N3D,residual%q(k+(j-1)*ndim:nq:neq*ndim,e))
#else
            gradient=MATMUL(refElPol%N2D,residual%q(k+(j-1)*ndim:nq:neq*ndim,e))
#endif
            local_squared(2)=local_squared(2)+SUM(this%volume_weights(:,element)*gradient**2)/ndim
          ENDDO
          sums(1:2,j)=sums(1:2,j)+local_squared
          peak(1:2,j)=MAX(peak(1:2,j),local_squared/measure)
        ENDDO
      ENDIF
#ifndef TOR3D
      CALL accumulate_trace_rows(e,residual%trace(:,e),face_sum)
#endif
    ENDDO
#ifdef TOR3D
    CALL measure_prism_traces(this,residual%trace,sums(3,:),peak(3,:),norms%measures(3))
#else
    DO face=1,Mesh%ukf
#ifdef PARALL
      IF(Mesh%ghostFaces(face)/=0)CYCLE
#endif
      norms%measures(3)=norms%measures(3)+this%face_measure(face)
      CALL measure_trace_face(face_sum(:,face),this%face_inverse_mass(:,:,face),this%face_measure(face),sums(3,:),peak(3,:))
    ENDDO
#endif
#ifdef PARALL
    CALL MPI_ALLREDUCE(MPI_IN_PLACE,sums,SIZE(sums),MPI_REAL8,MPI_SUM,MPI_COMM_WORLD,ierr)
    CALL MPI_ALLREDUCE(MPI_IN_PLACE,norms%measures,3,MPI_REAL8,MPI_SUM,MPI_COMM_WORLD,ierr)
    CALL MPI_ALLREDUCE(MPI_IN_PLACE,peak,SIZE(peak),MPI_REAL8,MPI_MAX,MPI_COMM_WORLD,ierr)
#endif
    norms%rms=0.d0
    DO k=1,3
      IF(norms%measures(k)>0.d0)norms%rms(k,:)=SQRT(sums(k,:)/norms%measures(k))
    ENDDO
    norms%local_max=SQRT(peak)
    DO j=1,neq
      norms%rms(:,j)=norms%rms(:,j)/numer%residual_scales(j)
      norms%local_max(:,j)=norms%local_max(:,j)/numer%residual_scales(j)
    ENDDO
    active_blocks=COUNT(norms%measures>0.d0)
    IF(active_blocks>0)norms%total_rms=SQRT(SUM(norms%rms**2)/(neq*active_blocks))
    IF(measure_timing)THEN
      norms%evaluation_seconds=residual%evaluation_seconds
      IF(clock_rate>0)THEN
        CALL SYSTEM_CLOCK(clock_end)
        norms%evaluation_seconds=norms%evaluation_seconds+REAL(clock_end-clock_start,8)/REAL(clock_rate,8)
      ENDIF
#ifdef PARALL
      CALL MPI_ALLREDUCE(MPI_IN_PLACE,norms%evaluation_seconds,1,MPI_REAL8,MPI_MAX,MPI_COMM_WORLD,ierr)
#endif
    ENDIF
  END SUBROUTINE compute_residual_norms

  SUBROUTINE measure_trace_face(load,inverse_mass,measure,sums,peak)
    REAL*8, INTENT(IN) :: load(:),inverse_mass(:,:),measure
    REAL*8, INTENT(INOUT) :: sums(:),peak(:)
    REAL*8 :: square
    INTEGER :: j,neq

    neq=SIZE(sums)
    DO j=1,neq
      square=DOT_PRODUCT(load(j::neq),MATMUL(inverse_mass,load(j::neq)))
      sums(j)=sums(j)+square
      peak(j)=MAX(peak(j),square/measure)
    ENDDO
  END SUBROUTINE measure_trace_face

#ifdef TOR3D
  SUBROUTINE measure_prism_traces(this,trace,sums,peak,measure)
    CLASS(hdg_residual_monitor_t), INTENT(IN) :: this
    REAL*8, INTENT(IN) :: trace(:,:)
    REAL*8, INTENT(INOUT) :: sums(:),peak(:),measure
    REAL*8 :: cap_load(phys%neq*refElPol%Nnodes2D)
    REAL*8, ALLOCATABLE :: lateral_load(:,:)
    INTEGER :: cap_block,lateral_block,layer,e,prism,previous,first,face,f

    cap_block=SIZE(cap_load)
    lateral_block=phys%neq*refElTor%Nfl
    ALLOCATE(lateral_load(lateral_block,Mesh%ukf))
    DO layer=1,numer%ntor
      lateral_load=0.d0
      DO e=1,Mesh%Nelems
        prism=(layer-1)*Mesh%Nelems+e
        ! Both prism rows incident on a cap enter the same periodic trace row.
#ifdef PARALL
        IF(Mesh%ghostElems(e)==0)THEN
#endif
          previous=MODULO(layer-2,numer%ntor)*Mesh%Nelems+e
          cap_load=trace(:cap_block,prism)+trace(SIZE(trace,1)-cap_block+1:,previous)
          measure=measure+this%cap_measure(e)
          CALL measure_trace_face(cap_load,this%cap_inverse_mass(:,:,e),this%cap_measure(e),sums,peak)
#ifdef PARALL
        ENDIF
#endif
        ! Ghost elements can contribute to an owned lateral face.
        DO f=1,refElPol%Nfaces
          IF(Mesh%Fdir(e,f))CYCLE
          face=Mesh%F(e,f)
#ifdef PARALL
          IF(Mesh%ghostFaces(face)/=0)CYCLE
#endif
          first=cap_block+(f-1)*lateral_block+1
          lateral_load(:,face)=lateral_load(:,face)+trace(first:first+lateral_block-1,prism)
        ENDDO
      ENDDO
      DO face=1,Mesh%ukf
#ifdef PARALL
        IF(Mesh%ghostFaces(face)/=0)CYCLE
#endif
        measure=measure+this%face_measure(face)
        CALL measure_trace_face(lateral_load(:,face),this%face_inverse_mass(:,:,face),this%face_measure(face),sums,peak)
      ENDDO
    ENDDO
  END SUBROUTINE measure_prism_traces
#else
  SUBROUTINE accumulate_trace_rows(element,trace_residual,face_sum)
    INTEGER, INTENT(IN) :: element
    REAL*8, INTENT(IN) :: trace_residual(:)
    REAL*8, INTENT(INOUT) :: face_sum(:,:)
    INTEGER :: f,face,offset,block,partner,other_element,other_face
    REAL*8 :: trace_difference(SIZE(face_sum,1))

    block=SIZE(face_sum,1)
    DO f=1,refElPol%Nfaces
      IF(Mesh%Fdir(element,f))CYCLE
      face=Mesh%F(element,f);offset=(f-1)*block
#ifdef PARALL
      IF(Mesh%ghostFaces(face)/=0)CYCLE
#endif
      face_sum(:,face)=face_sum(:,face)+trace_residual(offset+1:offset+block)
      IF(face<=Mesh%Nintfaces)CYCLE
      partner=Mesh%periodic_faces(face-Mesh%Nintfaces)
      IF(partner==0)CYCLE
      other_element=Mesh%extfaces(partner,1);other_face=Mesh%extfaces(partner,2)
      partner=Mesh%F(other_element,other_face)
      ! Periodic assembly inserts this row twice, replacing its own trace column
      ! by the paired column on the second insertion. Current traces can differ.
      trace_difference=sol%u_tilde((partner-1)*block+1:partner*block)- &
           sol%u_tilde((face-1)*block+1:face*block)
      face_sum(:,partner)=face_sum(:,partner)+trace_residual(offset+1:offset+block)+ &
           MATMUL(elMat%All(offset+1:offset+block,offset+1:offset+block,element),trace_difference)
    ENDDO
  END SUBROUTINE accumulate_trace_rows
#endif

  SUBROUTINE print_residual_norms(norms,detailed,output_unit)
    TYPE(hdg_residual_norms_t), INTENT(IN) :: norms
    LOGICAL, INTENT(IN) :: detailed
    INTEGER, OPTIONAL, INTENT(IN) :: output_unit
    INTEGER :: destination,j

    IF(MPIvar%glob_id/=0)RETURN
    destination=6
    IF(PRESENT(output_unit))destination=output_unit
    WRITE(destination,'(A,ES11.3,A,ES11.3,2A)') &
         'HDG residual before update: norm=',norms%total_rms, &
         '; target=',norms%target, &
         '; within target=',MERGE('yes','no ',norms%total_rms<=norms%target)
    WRITE(destination,'(A,3(1X,ES11.3))') &
         '  local peaks (conservation, gradient, trace):',MAXVAL(norms%local_max,DIM=2)
    IF(detailed)THEN
      WRITE(destination,'(A)')'  equation       U RMS          Q RMS        trace RMS         U peak          Q peak       trace peak'
      DO j=1,SIZE(norms%rms,2)
        WRITE(destination,'(2X,A10,6(1X,ES14.5))')TRIM(phys%conVarNam(j)),norms%rms(:,j),norms%local_max(:,j)
      ENDDO
      IF(utils%timing)WRITE(destination,'(A,ES11.3,A)') &
           '  HDG residual calculation wall time (max rank): ',norms%evaluation_seconds,' s'
    ENDIF
  END SUBROUTINE print_residual_norms
END MODULE hdg_residual_module

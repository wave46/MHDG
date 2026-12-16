MODULE adaptivity_alignment_module
  USE globals, ONLY: phys, refElPol, pv_sound_speed
  USE physics, ONLY: cons2phys, cons2phys_gradients
  USE reference_element, ONLY: cell_area_weights
  IMPLICIT NONE
  PRIVATE
  PUBLIC :: checkpoint_vertex_shapes, relative_gradient_tensor, gradient_shape

CONTAINS

  ! Average adjacent cell tensors at each vertex. Only aligned meshes need a shape.
  SUBROUTINE checkpoint_vertex_shapes(shape,inverse_length_at_vertex)
    USE globals, ONLY: adapt, Mesh
    REAL*8, ALLOCATABLE, INTENT(OUT) :: shape(:,:)
    REAL*8, ALLOCATABLE, OPTIONAL, INTENT(OUT) :: inverse_length_at_vertex(:)
    REAL*8, POINTER :: state(:,:,:,:), gradient(:,:,:,:,:,:)
    REAL*8, ALLOCATABLE :: plane_tensors(:,:), plane_weights(:)
    INTEGER :: nodes, plane, sector

    CALL checkpoint_plane_views(state,gradient,plane_weights)
#ifdef PARALL
    nodes = Mesh%Nno_glob
#else
    nodes = Mesh%Nnodes
#endif
    ALLOCATE(plane_tensors(4,nodes))
    IF (adapt%align_mesh) ALLOCATE(shape(3,nodes),source=0.d0)
    IF (PRESENT(inverse_length_at_vertex)) ALLOCATE(inverse_length_at_vertex(nodes),source=0.d0)

    DO sector=1,SIZE(state,4)
       DO plane=1,SIZE(state,2)
          CALL mean_plane_vertex_tensors(state(:,plane,:,sector),gradient(1:2,:,:,plane,:,sector),plane_tensors)
          IF (ALLOCATED(shape)) shape = shape+plane_weights(plane)*plane_tensors(1:3,:)
          IF (PRESENT(inverse_length_at_vertex)) &
               CALL tighten_gradient_lengths(plane_tensors(1:3,:),inverse_length_at_vertex)
       END DO
    END DO
    IF (ALLOCATED(shape)) CALL normalize_alignment_shapes(shape,adapt%alignment_max_stretch)
  END SUBROUTINE checkpoint_vertex_shapes

  SUBROUTINE checkpoint_plane_views(state,gradient,plane_weights)
    USE globals, ONLY: Mesh, sol
#ifdef TOR3D
    USE globals, ONLY: numer, refElTor
#endif
    REAL*8, POINTER, INTENT(OUT) :: state(:,:,:,:), gradient(:,:,:,:,:,:)
    REAL*8, ALLOCATABLE, INTENT(OUT) :: plane_weights(:)
    INTEGER :: spatial_dim, pol_nodes, tor_nodes, sectors

    spatial_dim = 2
    tor_nodes = 1
    sectors = 1
#ifdef TOR3D
    spatial_dim = 3
    tor_nodes = refElTor%Nnodes1D
    sectors = numer%ntor
#endif
    ALLOCATE(plane_weights(tor_nodes),source=1.d0)
#ifdef TOR3D
    ! Integrals of the toroidal nodal basis over equally sized sectors.
    plane_weights = MATMUL(TRANSPOSE(refElTor%N1D),refElTor%gauss_weights1D) / &
         (sectors*SUM(refElTor%gauss_weights1D))
#endif
    pol_nodes = Mesh%Nnodesperelem
    state(1:phys%neq*pol_nodes,1:tor_nodes,1:Mesh%Nelems,1:sectors) => sol%u_conv
    gradient(1:spatial_dim,1:phys%neq,1:pol_nodes,1:tor_nodes,1:Mesh%Nelems,1:sectors) => sol%q_conv
  END SUBROUTINE checkpoint_plane_views

  PURE SUBROUTINE tighten_gradient_lengths(tensors,inverse_length)
    REAL*8, INTENT(IN) :: tensors(:,:)
    REAL*8, INTENT(INOUT) :: inverse_length(:)
    REAL*8 :: eigenvalues(2)
    INTEGER :: vertex

    DO vertex=1,SIZE(tensors,2)
       eigenvalues = gradient_eigenvalues(tensors(:,vertex))
       inverse_length(vertex) = MAX(inverse_length(vertex),SQRT(MAX(0.d0,eigenvalues(1))))
    END DO
  END SUBROUTINE tighten_gradient_lengths

  PURE SUBROUTINE normalize_alignment_shapes(shape,cap)
    REAL*8, INTENT(INOUT) :: shape(:,:)
    REAL*8, INTENT(IN) :: cap
    REAL*8 :: mean_tensor(3)
    INTEGER :: vertex

    DO vertex=1,SIZE(shape,2)
       mean_tensor = shape(:,vertex)
       CALL gradient_shape(mean_tensor,cap,shape(:,vertex))
    END DO
  END SUBROUTINE normalize_alignment_shapes

  ! Rows 1:3 return mean xx, xy and yy. Row 4 counts the contributing triangles.
  SUBROUTINE mean_plane_vertex_tensors(state,gradient,vertex_sums)
    USE globals, ONLY: Mesh, adapt
#ifdef PARALL
    USE mpi, ONLY: MPI_ALLREDUCE, MPI_IN_PLACE, MPI_REAL8, MPI_SUM, MPI_COMM_WORLD
#endif
    REAL*8, INTENT(IN) :: state(:,:), gradient(:,:,:,:)
    REAL*8, INTENT(OUT) :: vertex_sums(:,:)
    INTEGER :: cell, vertex
#ifdef PARALL
    INTEGER :: ierr
#endif
    vertex_sums = 0.d0
#ifdef PARALL
    DO cell=1,Mesh%Nelems
       IF (Mesh%ghostElems(cell)/=0) CYCLE
       CALL add_cell_tensor(cell,Mesh%loc2glob_nodes(Mesh%T(cell,1:3)))
    END DO
    CALL MPI_ALLREDUCE(MPI_IN_PLACE,vertex_sums,SIZE(vertex_sums),MPI_REAL8,MPI_SUM,MPI_COMM_WORLD,ierr)
#else
    DO cell=1,Mesh%Nelems
       CALL add_cell_tensor(cell,Mesh%T(cell,1:3))
    END DO
#endif
    ! High-order nodes that are not triangle corners have no contributions.
    DO vertex=1,SIZE(vertex_sums,2)
       vertex_sums(1:3,vertex) = vertex_sums(1:3,vertex)/MAX(1.d0,vertex_sums(4,vertex))
    END DO
  CONTAINS
    SUBROUTINE add_cell_tensor(element,vertices)
      INTEGER, INTENT(IN) :: element, vertices(3)
      REAL*8 :: tensor(3)
      INTEGER :: corner, node

      CALL relative_gradient_tensor(Mesh%X(Mesh%T(element,:),:),state(:,element), &
           RESHAPE(gradient(:,:,:,element),[2*SIZE(state,1)]), &
           adapt%gradient_fields,tensor)
      DO corner=1,3
         node = vertices(corner)
         vertex_sums(:,node) = vertex_sums(:,node)+[tensor,1.d0]
      END DO
    END SUBROUTINE add_cell_tensor
  END SUBROUTINE mean_plane_vertex_tensors

  ! One donor triangle. Each selected physical field contributes
  ! integral(grad f * grad f^T) / integral(f^2), packed as xx, xy, yy in m^-2.
  SUBROUTINE relative_gradient_tensor(x,u,q,fields,tensor)
    REAL*8, INTENT(IN) :: x(:,:), u(:), q(:)
    INTEGER, INTENT(IN) :: fields(:)
    REAL*8, INTENT(OUT) :: tensor(3)
    REAL*8 :: state(refElPol%NGauss2D,phys%neq), physical(refElPol%NGauss2D,phys%npv)
    REAL*8 :: q_gauss(refElPol%NGauss2D,2*phys%neq), gradient(2,phys%npv)
    REAL*8 :: weights(refElPol%NGauss2D), moment(3,SIZE(fields)), g(2), norm_squared
    INTEGER :: k, i, scale_field

    state = MATMUL(refElPol%N2D,TRANSPOSE(RESHAPE(u,[phys%neq,SIZE(x,1)])))
    q_gauss = MATMUL(refElPol%N2D,TRANSPOSE(RESHAPE(q,[2*phys%neq,SIZE(x,1)])))/phys%lscale
    CALL cons2phys(state,physical)
    weights = cell_area_weights(refElPol,x)

    moment = 0.d0
    DO k=1,SIZE(weights)
       CALL cons2phys_gradients(state(k,:),physical(k,:),RESHAPE(q_gauss(k,:),[2,phys%neq]),gradient)
       DO i=1,SIZE(fields)
          g = gradient(:,fields(i))
          moment(:,i) = moment(:,i)+weights(k)*[g(1)**2,g(1)*g(2),g(2)**2]
       END DO
    END DO

    tensor = 0.d0
    DO i=1,SIZE(fields)
       scale_field = fields(i)
       ! The Ti/Te parallel velocity is normalized by cell RMS sound speed.
#ifdef TEMPERATURE
       IF (scale_field==2) scale_field = pv_sound_speed
#endif
       norm_squared = DOT_PRODUCT(weights,physical(:,scale_field)**2)
       IF (norm_squared>0.d0) tensor = tensor+moment(:,i)/norm_squared
    END DO
  END SUBROUTINE relative_gradient_tensor

  ! The steep axis has shape eigenvalue one. Its inverse length is zero for a uniform field.
  PURE SUBROUTINE gradient_shape(tensor,cap,shape,inverse_length)
    REAL*8, INTENT(IN) :: tensor(3),cap
    REAL*8, OPTIONAL, INTENT(OUT) :: shape(3)
    REAL*8, OPTIONAL, INTENT(OUT) :: inverse_length
    REAL*8 :: high,low,eigenvalues(2),normal(2),ratio,angle

    eigenvalues = gradient_eigenvalues(tensor)
    high = eigenvalues(1)
    IF (PRESENT(inverse_length)) inverse_length = SQRT(MAX(0.d0,high))
    IF (.NOT.PRESENT(shape)) RETURN
    shape = [1.d0,0.d0,1.d0]
    IF (high<=0.d0) RETURN
    low = eigenvalues(2)
    IF (low>=high .OR. cap==1.d0) RETURN
    angle = 0.5d0*ATAN2(2.d0*tensor(2),tensor(1)-tensor(3))
    normal = [COS(angle),SIN(angle)]
    ratio = MAX(1.d0/cap**2,low/high)
    shape = ratio*shape+(1.d0-ratio)*[normal(1)**2,normal(1)*normal(2),normal(2)**2]
  END SUBROUTINE gradient_shape

  PURE FUNCTION gradient_eigenvalues(tensor) RESULT(eigenvalues)
    REAL*8, INTENT(IN) :: tensor(3)
    REAL*8 :: eigenvalues(2), gap

    gap = HYPOT(tensor(1)-tensor(3),2.d0*tensor(2))
    eigenvalues = (tensor(1)+tensor(3)+[gap,-gap])/2.d0
  END FUNCTION gradient_eigenvalues

END MODULE adaptivity_alignment_module

MODULE adaptivity_alignment_module
  USE globals, ONLY: phys, refElPol, pv_sound_speed
  USE physics, ONLY: cons2phys, cons2phys_gradients
  USE reference_element, ONLY: cell_area_weights
  IMPLICIT NONE
  PRIVATE
  PUBLIC :: checkpoint_vertex_shapes, relative_gradient_tensor, gradient_shape

CONTAINS

  ! One shape per vertex, obtained from the mean tensor of the adjacent triangles.
  SUBROUTINE checkpoint_vertex_shapes(shape,inverse_length_at_vertex)
    USE globals, ONLY: adapt, sol
    REAL*8, ALLOCATABLE, INTENT(OUT) :: shape(:,:)
    REAL*8, ALLOCATABLE, OPTIONAL, INTENT(OUT) :: inverse_length_at_vertex(:)
    REAL*8, ALLOCATABLE :: vertex_sums(:,:)
    REAL*8 :: mean_tensor(3), inverse_length, stretch
    INTEGER :: vertex

    CALL sum_tensors_at_vertices(sol%u_conv,sol%q_conv,vertex_sums)
    ALLOCATE(shape(3,SIZE(vertex_sums,2)))
    IF (PRESENT(inverse_length_at_vertex)) ALLOCATE(inverse_length_at_vertex(SIZE(shape,2)))
    stretch = MERGE(adapt%alignment_max_stretch,1.d0,adapt%align_mesh)
    DO vertex=1,SIZE(shape,2)
       ! High-order nodes that are not triangle corners have no contributions.
       mean_tensor = vertex_sums(1:3,vertex)/MAX(1.d0,vertex_sums(4,vertex))
       CALL gradient_shape(mean_tensor,stretch,shape(:,vertex),inverse_length)
       IF (PRESENT(inverse_length_at_vertex)) inverse_length_at_vertex(vertex) = inverse_length
    END DO
  END SUBROUTINE checkpoint_vertex_shapes

  ! Rows 1:3 sum xx, xy and yy. Row 4 counts the contributing triangles.
  SUBROUTINE sum_tensors_at_vertices(state,gradient,vertex_sums)
    USE globals, ONLY: Mesh, adapt
#ifdef PARALL
    USE mpi, ONLY: MPI_ALLREDUCE, MPI_IN_PLACE, MPI_REAL8, MPI_SUM, MPI_COMM_WORLD
#endif
    REAL*8, INTENT(IN) :: state(phys%neq*Mesh%Nnodesperelem,Mesh%Nelems)
    REAL*8, INTENT(IN) :: gradient(2*SIZE(state,1),Mesh%Nelems)
    REAL*8, ALLOCATABLE, INTENT(OUT) :: vertex_sums(:,:)
    INTEGER :: cell
#ifdef PARALL
    INTEGER :: ierr
    ALLOCATE(vertex_sums(4,Mesh%Nno_glob),source=0.d0)
    DO cell=1,Mesh%Nelems
       IF (Mesh%ghostElems(cell)/=0) CYCLE
       CALL add_cell_tensor(cell,Mesh%loc2glob_nodes(Mesh%T(cell,1:3)))
    END DO
    CALL MPI_ALLREDUCE(MPI_IN_PLACE,vertex_sums,SIZE(vertex_sums),MPI_REAL8,MPI_SUM,MPI_COMM_WORLD,ierr)
#else
    ALLOCATE(vertex_sums(4,Mesh%Nnodes),source=0.d0)
    DO cell=1,Mesh%Nelems
       CALL add_cell_tensor(cell,Mesh%T(cell,1:3))
    END DO
#endif
  CONTAINS
    SUBROUTINE add_cell_tensor(element,vertices)
      INTEGER, INTENT(IN) :: element, vertices(3)
      REAL*8 :: tensor(3)
      INTEGER :: corner, vertex

      CALL relative_gradient_tensor(Mesh%X(Mesh%T(element,:),:),state(:,element),gradient(:,element), &
           adapt%gradient_fields,tensor)
      DO corner=1,3
         vertex = vertices(corner)
         vertex_sums(:,vertex) = vertex_sums(:,vertex)+[tensor,1.d0]
      END DO
    END SUBROUTINE add_cell_tensor
  END SUBROUTINE sum_tensors_at_vertices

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
    REAL*8, INTENT(OUT) :: shape(3)
    REAL*8, OPTIONAL, INTENT(OUT) :: inverse_length
    REAL*8 :: high,low,normal(2),ratio

    CALL principal_axes(tensor,high,low,normal)
    IF (PRESENT(inverse_length)) inverse_length = SQRT(MAX(0.d0,high))
    shape = [1.d0,0.d0,1.d0]
    IF (high<=0.d0) RETURN
    ratio = MAX(1.d0/cap**2,low/high)
    shape = ratio*shape+(1.d0-ratio)*[normal(1)**2,normal(1)*normal(2),normal(2)**2]
  END SUBROUTINE gradient_shape

  PURE SUBROUTINE principal_axes(a,high,low,axis)
    REAL*8, INTENT(IN) :: a(3)
    REAL*8, INTENT(OUT) :: high,low,axis(2)
    REAL*8 :: radius,angle
    radius = HYPOT(a(1)-a(3),2.d0*a(2))
    high = (a(1)+a(3)+radius)/2.d0
    low = (a(1)+a(3)-radius)/2.d0
    angle = 0.d0
    IF (radius>0.d0) angle = 0.5d0*ATAN2(2.d0*a(2),a(1)-a(3))
    axis = [COS(angle),SIN(angle)]
  END SUBROUTINE principal_axes

END MODULE adaptivity_alignment_module

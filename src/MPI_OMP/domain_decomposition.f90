MODULE domain_decomposition_module
  USE MPI_OMP
  USE globals
  USE adaptivity_common_module, ONLY: unique_1D, unique_stable, quicksort_int
  USE preprocess, ONLY: GetFaces_mod
  IMPLICIT NONE
#ifdef WITH_METIS
  INTEGER, PARAMETER, PRIVATE :: metis_ok = 1
  PRIVATE :: partition_with_metis, metis_graph_partition, relabel_metis_partitions
#endif

CONTAINS


#ifdef WITH_METIS
  SUBROUTINE partition_with_metis(ndiv, interior_faces, element_partition, partition_found)
    INTEGER, INTENT(IN) :: ndiv, interior_faces(:,:)
    INTEGER, INTENT(OUT) :: element_partition(:)
    LOGICAL, INTENT(OUT) :: partition_found
    INTEGER :: ierr, elements, element, counts(ndiv), status

    elements = SIZE(element_partition)
    IF (ndiv > elements) ERROR STOP 'METIS partitioning requires at least one element per rank'
    IF (MPIvar%glob_id == 0) THEN
       CALL metis_graph_partition(ndiv, interior_faces, element_partition, status)
       IF (status /= metis_ok) THEN
          WRITE(*,'(A,I0)') 'METIS partitioning failed with status ', status
          CALL MPI_ABORT(MPI_COMM_WORLD, 1, ierr)
       ENDIF
       counts = 0
       DO element = 1, elements
          counts(element_partition(element)) = counts(element_partition(element)) + 1
       ENDDO
       partition_found = ALL(counts > 0)
       IF (partition_found) THEN
          CALL relabel_metis_partitions(element_partition, counts, interior_faces, Mesh%extfaces, Mesh%F)
          IF (utils%printint > 0) WRITE(*,'(A,I0,A,I0,A,I0,A,I0)') 'METIS partitioning: ', ndiv, &
               ' ranks, cut faces ', COUNT(element_partition(interior_faces(:,1)) /= element_partition(interior_faces(:,3))), &
               ', owned element range ', MINVAL(counts), ' to ', MAXVAL(counts)
       ELSEIF (utils%printint > 0) THEN
          WRITE(*,'(A)') 'WARNING: METIS returned an empty partition. Using geometric partitioning.'
       ENDIF
    ENDIF
    CALL MPI_BCAST(partition_found, 1, MPI_LOGICAL, 0, MPI_COMM_WORLD, ierr)
    IF (partition_found) CALL MPI_BCAST(element_partition, elements, MPI_INTEGER, 0, MPI_COMM_WORLD, ierr)
  END SUBROUTINE partition_with_metis

  SUBROUTINE metis_graph_partition(ndiv, interior_faces, element_partition, status)
    USE, INTRINSIC :: ISO_C_BINDING, ONLY: C_INT, C_INT32_T, C_INT64_T, C_PTR, C_NULL_PTR
    INTEGER, INTENT(IN) :: ndiv, interior_faces(:,:)
    INTEGER, INTENT(OUT) :: element_partition(:), status

#if MHDG_METIS_INDEX_BITS == 32
    INTEGER, PARAMETER :: idx_kind = C_INT32_T
#elif MHDG_METIS_INDEX_BITS == 64
    INTEGER, PARAMETER :: idx_kind = C_INT64_T
#else
#error METIS=yes requires a metis.h with IDXTYPEWIDTH equal to 32 or 64
#endif

    INTEGER, PARAMETER :: metis_memory_error = -3, metis_options = 40
    ! METIS 5's zero-based option indices converted to Fortran array positions.
    INTEGER, PARAMETER :: opt_seed = 9, opt_contiguous = 12
    INTEGER :: element, face, left, right, elements, faces
    INTEGER(idx_kind), ALLOCATABLE :: offsets(:), next_entry(:), neighbors(:), labels(:)
    INTEGER(idx_kind) :: vertices, constraints, parts, edge_cut, options(metis_options)

    INTERFACE
       FUNCTION metis_defaults(options) BIND(C, NAME='METIS_SetDefaultOptions') RESULT(status)
         IMPORT :: C_INT, idx_kind
         INTEGER(idx_kind), INTENT(OUT) :: options(*)
         INTEGER(C_INT) :: status
       END FUNCTION metis_defaults

       FUNCTION metis_partition(vertices, constraints, offsets, neighbors, weights, sizes, edge_weights, &
            parts, target_weights, imbalance, options, edge_cut, labels) BIND(C, NAME='METIS_PartGraphKway') RESULT(status)
         IMPORT :: C_INT, C_PTR, idx_kind
         INTEGER(idx_kind), INTENT(IN) :: vertices, constraints, offsets(*), neighbors(*), parts, options(*)
         TYPE(C_PTR), VALUE :: weights, sizes, edge_weights, target_weights, imbalance
         INTEGER(idx_kind), INTENT(OUT) :: edge_cut, labels(*)
         INTEGER(C_INT) :: status
       END FUNCTION metis_partition
    END INTERFACE

    ! Build the zero-based dual graph from pairs of elements sharing an interior face.
    elements = SIZE(element_partition)
    faces = SIZE(interior_faces,1)
    IF (2*INT(faces,C_INT64_T) > HUGE(0_idx_kind)) ERROR STOP 'METIS mesh exceeds the library index width'
    ALLOCATE(offsets(elements+1), source=0_idx_kind)
    DO face = 1, faces
       left = interior_faces(face,1)
       right = interior_faces(face,3)
       IF (left == right) CYCLE
       offsets(left+1) = offsets(left+1) + 1
       offsets(right+1) = offsets(right+1) + 1
    ENDDO
    DO element = 1, elements
       offsets(element+1) = offsets(element+1) + offsets(element)
    ENDDO

    next_entry = offsets(:elements) + 1
    ALLOCATE(neighbors(MAX(1_idx_kind,offsets(elements+1))), labels(elements))
    DO face = 1, faces
       left = interior_faces(face,1)
       right = interior_faces(face,3)
       IF (left == right) CYCLE
       neighbors(next_entry(left)) = right - 1
       neighbors(next_entry(right)) = left - 1
       next_entry(left) = next_entry(left) + 1
       next_entry(right) = next_entry(right) + 1
    ENDDO

    vertices = elements
    constraints = 1
    parts = ndiv
    status = metis_defaults(options)
    IF (status /= metis_ok) RETURN
    options(opt_seed) = 1
    options(opt_contiguous) = 1
    status = metis_partition(vertices, constraints, offsets, neighbors, C_NULL_PTR, C_NULL_PTR, C_NULL_PTR, &
         parts, C_NULL_PTR, C_NULL_PTR, options, edge_cut, labels)
    IF (status /= metis_ok .AND. status /= metis_memory_error) THEN
       ! Disconnected meshes need partitioning without the contiguity constraint.
       options(opt_contiguous) = 0
       status = metis_partition(vertices, constraints, offsets, neighbors, C_NULL_PTR, C_NULL_PTR, C_NULL_PTR, &
            parts, C_NULL_PTR, C_NULL_PTR, options, edge_cut, labels)
    ENDIF
    IF (status == metis_ok) element_partition = INT(labels) + 1
  END SUBROUTINE metis_graph_partition

  SUBROUTINE relabel_metis_partitions(partition, owned_elements, interior_faces, exterior_faces, element_faces)
    INTEGER, INTENT(INOUT) :: partition(:)
    INTEGER, INTENT(IN) :: owned_elements(:), interior_faces(:,:), exterior_faces(:,:), element_faces(:,:)
    INTEGER :: ndiv, element, face, side, left, right, part, neighbor, first, second, i
    INTEGER :: ninterior
    INTEGER :: base_faces(SIZE(owned_elements)), last_seen(SIZE(owned_elements))
    INTEGER :: rank_order(SIZE(owned_elements)), best_order(SIZE(owned_elements)), counters(SIZE(owned_elements))
    INTEGER, ALLOCATABLE :: shared_faces(:,:), ghost_elements(:,:)
    REAL*8 :: mean_elements, mean_faces, initial_cost, best_cost, previous_cost

    ndiv = SIZE(owned_elements)
    ninterior = SIZE(interior_faces,1)
    ALLOCATE(shared_faces(ndiv,ndiv), ghost_elements(ndiv,ndiv), source=0)
    base_faces = 0
    DO face = 1, ninterior
       left = partition(interior_faces(face,1))
       right = partition(interior_faces(face,3))
       IF (left == right) THEN
          base_faces(left) = base_faces(left) + 1
       ELSE
          shared_faces(left,right) = shared_faces(left,right) + 1
          shared_faces(right,left) = shared_faces(right,left) + 1
       ENDIF
    ENDDO
    DO face = 1, SIZE(exterior_faces,1)
       part = partition(exterior_faces(face,1))
       base_faces(part) = base_faces(part) + 1
    ENDDO

    ! Count a remote element once per neighbouring partition even if it shares several faces.
    last_seen = 0
    DO element = 1, SIZE(partition)
       part = partition(element)
       DO side = 1, SIZE(element_faces,2)
          face = element_faces(element,side)
          IF (face < 1 .OR. face > ninterior) CYCLE
          neighbor = partition(interior_faces(face,1))
          IF (neighbor == part) neighbor = partition(interior_faces(face,3))
          IF (neighbor == part .OR. last_seen(neighbor) == element) CYCLE
          last_seen(neighbor) = element
          ghost_elements(part,neighbor) = ghost_elements(part,neighbor) + 1
       ENDDO
    ENDDO

    mean_elements = DBLE(SIZE(partition))/ndiv
    mean_faces = DBLE(ninterior+SIZE(exterior_faces,1))/ndiv
    rank_order = [(i, i=1,ndiv)]
    best_order = rank_order
    initial_cost = peak_work(rank_order)
    best_cost = initial_cost
    IF (ndiv <= 8) THEN
       ! Heap's algorithm enumerates every possible rank ordering for a small job.
       counters = 0
       second = 2
       DO WHILE (second <= ndiv)
          IF (counters(second) < second-1) THEN
             first = MERGE(1,counters(second)+1,MOD(second,2) == 1)
             rank_order([first,second]) = rank_order([second,first])
             CALL consider_order()
             counters(second) = counters(second) + 1
             second = 2
          ELSE
             counters(second) = 0
             second = second + 1
          ENDIF
       ENDDO
    ELSE
       ! For larger jobs, improve the current ordering by swapping pairs of ranks.
       DO
          previous_cost = best_cost
          DO first = 1, ndiv-1
             DO second = first+1, ndiv
                rank_order = best_order
                rank_order([first,second]) = rank_order([second,first])
                CALL consider_order()
             ENDDO
          ENDDO
          IF (best_cost >= previous_cost) EXIT
       ENDDO
    ENDIF

    partition = best_order(partition)
    IF (utils%printint > 0) WRITE(*,'(A,F7.3,A,F7.3)') 'METIS estimated peak rank load: ', initial_cost, ' -> ', best_cost

  CONTAINS

    REAL*8 FUNCTION peak_work(order) RESULT(cost)
      INTEGER, INTENT(IN) :: order(:)
      LOGICAL :: higher(SIZE(order))
      INTEGER :: slot, elements, faces

      ! Revival estimates face work by assigning each cut face to the lower rank.
      ! The shared mesh constructor resolves actual owners after relabeling.
      cost = 0.d0
      DO slot = 1, SIZE(order)
         higher = order > order(slot)
         elements = owned_elements(slot) + SUM(ghost_elements(:,slot), MASK=higher)
         faces = base_faces(slot) + SUM(shared_faces(:,slot), MASK=higher)
         cost = MAX(cost, elements/mean_elements, faces/mean_faces)
      ENDDO
    END FUNCTION peak_work

    SUBROUTINE consider_order()
      REAL*8 :: cost
      cost = peak_work(rank_order)
      IF (cost < best_cost - 1.d-12) THEN
         best_cost = cost
         best_order = rank_order
      ENDIF
    END SUBROUTINE consider_order
  END SUBROUTINE relabel_metis_partitions
#endif

  SUBROUTINE split_mesh(ndiv, divtype, verbose)

    INTEGER, INTENT(IN)                     :: nDiv, divType
    LOGICAL, INTENT(IN)                     :: verbose

    TYPE DD_mesh
       INTEGER, ALLOCATABLE                 :: TT(:,:), intfaces_loc(:,:), extfaces_loc(:,:), TTb_CON(:,:), Tb(:,:)
       REAL*8, ALLOCATABLE                  :: XX(:,:)
       INTEGER, ALLOCATABLE                 :: loc2glob_fa(:), loc2glob_el(:), reptFaces(:), ghostFaces(:), ghostElems(:), loc2glob_no(:), ghostFlp(:),&
            & mapextfa_loc(:), Tb_sizes(:), GhelsPro(:), GhelsLoc(:), boundaryFlag(:)
       INTEGER                              :: Nfaces, Nnodes, Nelems, Ndim, Nnodesperelem, Nnodesperface, Nintfaces, NextFaces, elemType
    ENDTYPE DD_mesh

    TYPE(DD_mesh)                           :: M(nDiv)

    INTEGER, POINTER, DIMENSION(:,:)        :: intfaces_glob => NULL(), extfaces_glob => NULL(), T => NULL(), TTb => NULL()
    INTEGER, POINTER, DIMENSION(:)          :: boundaryFlag => NULL()
    REAL*8, POINTER, DIMENSION(:,:)         :: X => NULL()

    INTEGER                                 :: elemType, Nvert, n_ext_faces, n_int_faces, Nelems, Nfaces, Nnodes, Nnodes_mean, Nelems_mean, Nel_tot
    INTEGER                                 :: Nel_loc, n_boundaries
    INTEGER                                 :: iel, it, i , j, ii, jj, counter, clg, offset, ifa, iface, ib, n, ierr, b1, b2, n1, n2, s
    INTEGER, PARAMETER                      :: imax = 1000
    INTEGER                                 :: Efaces(refElPol%Nfaces, refElPol%Nfacenodeslin)
    INTEGER, ALLOCATABLE, DIMENSION(:)      :: element_partition, invmap, loc2glob_fa, loc2glob_el, reptFaces, ghostFaces, faceglo, nodes, unique_boundaryFlag, Tb_prov_unique, mapextf_unique, checkFaces
    INTEGER, ALLOCATABLE, DIMENSION(:)      :: nodesfix, mapTfix, Tb_sizes, mapextf, flipFace, indices, indices2, auxext, auxflp, boundaryFlag_loc
    INTEGER, ALLOCATABLE, DIMENSION(:,:)    :: Tprov, Tfix, Tp, Tbprov_temp, intfaces, extfaces, Tb_bound, Tb_prov, T_CON, Tb_loc, loc2glob_faces
    REAL*8, ALLOCATABLE, DIMENSION(:,:)     :: Xprov
    LOGICAL, ALLOCATABLE, DIMENSION(:)      :: ind
    REAL*8                                  :: xcenter, ycenter, step, theta0, theta1, angle, tol = 1e-6, pi_loc
    REAL*8, ALLOCATABLE                     :: xb(:), yb(:), thetab(:), theta(:)
    LOGICAL                                 :: redo, check, use_metis
    REAL*8                                  :: RotMat(2,2)

    NULLIFY(intfaces_glob, extfaces_glob, T, TTb, boundaryFlag, X)

    IF(MPIvar%glob_id .EQ. 0) THEN
       WRITE(*,*) "*************************************************"
       WRITE(*,*) "            DOMAIN DECOMPOSITION                 "
       WRITE(*,*) "*************************************************"
    ENDIF

    pi_loc = 4.D0*DATAN(1.D0)

    elemType     = refElPol%elemType
    Nvert        = refElPol%Nvertices
    n_ext_faces  = Mesh%Nextfaces
    n_int_faces  = Mesh%Nintfaces

    intfaces_glob => Mesh%intfaces
    extfaces_glob => Mesh%extfaces

    Nelems = Mesh%Nelems
    Nfaces = Mesh%Nfaces
    Nnodes = Mesh%Nnodes

    Nnodes_mean = FLOOR(REAL(Nnodes/ndiv))
    Nelems_mean = FLOOR(REAL(Nelems/ndiv))

    ! rescale back to physical values
    Mesh%X = Mesh%X*phys%lscale

    X => Mesh%X
    T => Mesh%T

    ! Apply shift back if axisymmetric case
    IF ((switch%axisym .AND. switch%testcase .GE. 60 .AND. switch%testcase .LT. 80) .OR. (switch%axisym .AND. MINVAL(Mesh%X(:,1)) < tol)) THEN
       X(:, 1) = X(:, 1) - geom%R0
    END IF

    boundaryFlag => Mesh%boundaryFlag
    TTb => Mesh%Tb

    CALL UNIQUE_STABLE(boundaryFlag,unique_boundaryFlag)
    n_boundaries = SIZE(unique_boundaryFlag)

    ALLOCATE(Tb_sizes(n_boundaries))
    Tb_sizes = 0
    counter = 1

    DO i = 1, n_boundaries
       Tb_sizes(i) = COUNT(boundaryFlag .EQ. unique_boundaryFlag(i))
    ENDDO

    angle = 0
    redo = .TRUE.

    xcenter = 0.5*(MAXVAL(X(:,1))+MINVAL(X(:,1)))
    ycenter = 0.5*(MAXVAL(X(:,2))+MINVAL(X(:,2)))

    ALLOCATE(xb(Nelems))
    ALLOCATE(yb(Nelems))
    ALLOCATE(thetab(Nelems))
    ALLOCATE(theta(nDiv+1))
    ALLOCATE(ind(Nelems), element_partition(Nelems))
    use_metis = .FALSE.
#ifdef WITH_METIS
    IF (switch%dd_metis .AND. nDiv > 1) CALL partition_with_metis(nDiv, intfaces_glob, element_partition, use_metis)
#endif

    ! keep on rotating the mesh if no good partition is found
    DO WHILE(redo)

       CALL MPI_BARRIER(MPI_COMM_WORLD, ierr)


       IF (use_metis) THEN
          redo = .FALSE.
       ELSE
          IF(MPIvar%glob_id .EQ. 0) THEN
             WRITE(*,*) "Angle of rotation: ", angle
          ENDIF


          !*********************** Mesh's info ************************!


          xb = 0.
          yb = 0.
          thetab = 0.
          theta = 0.

          DO iel = 1, Nelems
             xb(iel) = SUM(X(T(iel,1:Nvert),1))/REAL(Nvert)
             yb(iel) = SUM(X(T(iel,1:Nvert),2))/REAL(Nvert)
          ENDDO

          SELECT CASE (divType)
          CASE (1)
             ! Radial division
             DO iel = 1,Nelems
                thetab(iel) = ATAN(yb(iel),xb(iel))
                IF (thetab(iel) .LT. 0) THEN
                   thetab(iel) = thetab(iel) + 2*pi_loc
                ENDIF
             ENDDO
          CASE (2)
             ! X division
             thetab = xb
             step = (MAXVAL(X(:,1)) - MINVAL(X(:,1))) / REAL(nDiv)
             theta = [(MINVAL(X(:,1)) + (i - 1) * step, i = 1, nDiv + 1)]
          CASE (3)
             ! Y division
             thetab = yb
             step = (MAXVAL(X(:,2)) - MINVAL(X(:,2))) / REAL(nDiv)
             theta = [(MINVAL(X(:,2)) + (i - 1) * step, i = 1, nDiv + 1)]
          CASE DEFAULT
             WRITE(*,*) "Option not supported for divType, domain decompositon. STOP."
             STOP
          END SELECT


          !******************** Balancing Division *********************!

          ! !***** Division Loop->ndiv-1 *****!
          !

          DO WHILE(redo)

             redo = .FALSE.
             Nel_tot = 0
             Nel_loc = 0

             ! Balance equation
             DO it = 1, nDiv - 1
                theta0 = theta(it)
                theta1 = theta(it+2)

                DO i = 1, imax
                   Nel_loc = 0
                   DO j = 1, SIZE(thetab)
                      IF((thetab(j) .GT. theta(it)) .AND. (thetab(j) .LT. theta(it+1))) THEN
                         Nel_loc = Nel_loc + 1
                      ENDIF
                   ENDDO

                   IF((Nel_loc-Nelems_mean) .GT. 5) THEN
                      theta1 = theta(it+1)
                      theta(it+1) = 0.5*(theta0+theta1)
                   ELSEIF((Nel_loc-Nelems_mean) .LT. -5) THEN
                      theta0 = theta(it+1)
                      theta(it+1) = 0.5*(theta0+theta1)
                   ELSE
                      ! partitions are well balanced
                      EXIT
                   ENDIF
                ENDDO

                IF(i .EQ. imax+1) THEN
                   !WRITE(*,*) "redo"
                   redo = .TRUE.
                ENDIF
                Nel_tot = Nel_tot + Nel_loc
             ENDDO
          ENDDO

          Nel_tot = 0
          element_partition = 0
          DO it = 1, SIZE(theta)-1
             Nel_loc = 0
             DO i = 1, SIZE(thetab)
                IF((thetab(i) .GT. theta(it)) .AND. (thetab(i) .LT. theta(it+1))) THEN
                   Nel_loc = Nel_loc + 1
                   element_partition(i) = it
                ENDIF
             ENDDO
             IF(verbose) THEN
                IF(MPIvar%glob_id .EQ. 0) THEN
                   WRITE(*,*) "Number of elements per division:", Nelems_mean, Nel_loc
                ENDIF
             ENDIF

             Nel_tot = Nel_tot + Nel_loc
          ENDDO

          IF(Nel_tot .NE. Nelems) THEN
             IF(verbose) THEN
                IF(MPIvar%glob_id .EQ. 0) THEN
                   WRITE(*,*) 'Error in numbering of elements: ', Nel_tot, Nelems
                ENDIF
             ENDIF
             redo = .TRUE.
          ENDIF

#ifdef PARALL
          ! Use MPI_Allreduce to check if any process encountered the exit condition
          CALL MPI_Allreduce(MPI_IN_PLACE, redo, 1, MPI_LOGICAL, MPI_LOR, MPI_COMM_WORLD, ierr)
#endif

          IF(redo) THEN
             EXIT
          ENDIF

       ENDIF

       CALL MPI_BARRIER(MPI_COMM_WORLD, ierr)

#ifndef PARALL
       DO it = 1, nDiv
#else
          DO it = MPIvar%glob_id + 1, MPIvar%glob_id + 1
#endif
             IF(verbose) THEN
                WRITE(*,*) "Division: ", it
             ENDIF

             ! Local elements stay in global ID order. The lower rank carries the
             ! neighbour across each cut face, as in the geometric decomposition.
             ind = element_partition == it
             DO i = 1, n_int_faces
                b1 = intfaces_glob(i,1)
                b2 = intfaces_glob(i,3)
                IF (element_partition(b1) == it .AND. element_partition(b2) > it) ind(b2) = .TRUE.
                IF (element_partition(b2) == it .AND. element_partition(b1) > it) ind(b1) = .TRUE.
             ENDDO
             loc2glob_el = PACK([(i, i=1,Nelems)], ind)
             M(it)%ghostElems = MERGE(1,0,element_partition(loc2glob_el) /= it)

             IF(verbose) THEN
                IF(MPIvar%glob_id .EQ. 0) THEN
                   WRITE(*,*) "Generate X and T for the current division"
                ENDIF
             ENDIF

             ALLOCATE(Tprov(COUNT(ind .EQV. .TRUE.),Mesh%Nnodesperelem))
             ALLOCATE(Tfix(SIZE(Tprov,1), Mesh%Nnodesperelem))
             Tprov = 0
             Tfix = 0

             counter = 1
             DO i = 1, SIZE(ind)
                IF(ind(i)) THEN
                   Tprov(counter,:) = T(i,:)
                   counter = counter + 1
                ENDIF
             ENDDO

             CALL UNIQUE_1D(RESHAPE(Tprov, [SIZE(Tprov,1)*SIZE(Tprov,2)]), nodes)

             ALLOCATE(Xprov(SIZE(nodes),Mesh%ndim))
             Xprov = X(nodes,:)

             ALLOCATE(mapTfix(SIZE(nodes)))
             mapTfix = nodes

             ALLOCATE(invmap(mapTfix(SIZE(mapTfix))))
             invmap = 0
             DO i = 1, SIZE(mapTfix)
                invmap(mapTfix(i)) = i
             ENDDO

             DO i = 1, SIZE(Tprov, 1)
                DO j = 1, SIZE(Tprov, 2)
                   Tfix(i, j) = invmap(Tprov(i, j))
                ENDDO
             ENDDO

             ! nodesfix is allocated in here
             CALL UNIQUE_1D(RESHAPE(Tfix, [SIZE(Tfix,1)*SIZE(Tfix,2)]),nodesfix)

             ! check that everything is ok so far...
             IF (ALL(nodesfix .NE. (/(j, j=1,MAXVAL(Tfix))/))) THEN
                IF(verbose) THEN
                   WRITE(*,*) 'Problem in fixed connectivity. Retrying.'
                ENDIF
                redo = .TRUE.
                !EXIT
             ENDIF

#ifdef PARALL
             ! Use MPI_Allreduce to check if any process encountered the exit condition
             CALL MPI_Allreduce(MPI_IN_PLACE, redo, 1, MPI_LOGICAL, MPI_LOR, MPI_COMM_WORLD, ierr)
#endif
             IF(redo) THEN
                EXIT
             ENDIF

             IF(verbose) THEN
                IF(MPIvar%glob_id .EQ. 0) THEN
                   WRITE(*,*) "Create loc2glob_fa: interior faces"
                ENDIF
             ENDIF

             ! Get faces takes ages!!
             CALL GetFaces_mod(Tfix(:,1:Nvert), intfaces, extFaces)

             ALLOCATE(M(it)%intfaces_loc(SIZE(intfaces,1),SIZE(intfaces,2)))
             ALLOCATE(M(it)%extfaces_loc(SIZE(extfaces,1),SIZE(extfaces,2)))

             M(it)%intfaces_loc = intfaces
             M(it)%extfaces_loc = extfaces
             M(it)%Nfaces = SIZE(intfaces,1) + SIZE(extfaces,1)
             M(it)%Nintfaces = SIZE(intfaces,1)
             M(it)%Nextfaces = SIZE(extfaces,1)
             M(it)%Nnodesperface = refElPol%nDeg + 1
             M(it)%elemType = Mesh%elemType

             ALLOCATE(loc2glob_fa(M(it)%Nfaces))
             ALLOCATE(reptFaces(M(it)%Nfaces))
             ALLOCATE(faceglo(5))

             loc2glob_fa = 0
             reptFaces = 0
             faceglo = 0

             DO j = 1, SIZE(intfaces,1)

                faceglo(1) = loc2glob_el(intfaces(j,1))
                faceglo(2) = intfaces(j,2)
                faceglo(3) = loc2glob_el(intfaces(j,3))
                faceglo(4) = intfaces(j,4)
                faceglo(5) = intfaces(j,5)

                DO jj = 1, SIZE(intFaces_Glob,1)
                   IF(SUM(ABS(intFaces_Glob(jj,:)-faceglo)) .EQ. 0) THEN
                      loc2glob_fa(j) = jj
                   ENDIF
                ENDDO

                IF(loc2glob_fa(j) .EQ. 0) THEN
                   WRITE(*,*) "Problem in the creation of loc2glob_fa. STOP"
                   STOP
                ENDIF
             ENDDO
             IF(verbose) THEN
                IF(MPIvar%glob_id .EQ. 0) THEN
                   WRITE(*,*) "Generate boundary connectivity for the current division."
                ENDIF
             ENDIF

             offset = 0
             ALLOCATE(Tb_loc(SIZE(TTb,1),SIZE(TTb,2)))
             ALLOCATE(boundaryFlag_loc(SIZE(TTb,1)))
             boundaryFlag_loc = 0
             Tb_sizes = 0
             Tb_loc = 0
             clg = 1


             DO ib = 1, n_boundaries
                n = COUNT(boundaryFlag .EQ. unique_boundaryFlag(ib))
                ALLOCATE(Tb_bound(n, Mesh%Nnodesperface))
                Tb_bound = 0

                counter = 1
                DO i = 1, SIZE(boundaryFlag)
                   IF(boundaryFlag(i) .EQ. unique_boundaryFlag(ib)) THEN
                      ! A graph cut can include both end nodes without the boundary element.
                      IF (use_metis .AND. .NOT. ind(extfaces_glob(i,1))) CYCLE
                      Tb_bound(counter,:) = TTb(i, :)
                      counter = counter + 1
                   ENDIF
                ENDDO

                n = counter - 1
                ALLOCATE(Tbprov_temp(n, Mesh%Nnodesperface))
                Tbprov_temp = 0

                counter = 1

                DO ifa = 1, n
                   IF(ANY(Tprov .EQ. Tb_bound(ifa,1)) .AND. ANY(Tprov .EQ. Tb_bound(ifa,SIZE(Tb_bound,2)))) THEN
                      Tbprov_temp(counter,:) = Tb_bound(ifa,:)
                      counter = counter + 1

                      DO j = 1, SIZE(TTb,1)
                         IF(ALL(TTb(j, :) .EQ. Tb_bound(ifa,:))) THEN
                            loc2glob_fa(clg+M(it)%Nintfaces) = j+n_int_faces
                            EXIT
                         ENDIF

                         IF(j > SIZE(TTb,1)) THEN
                            WRITE(*,*) "Problem in the creation of loc2glob_fa. STOP."
                            STOP
                         ENDIF
                      ENDDO

                      clg = clg + 1
                   ENDIF
                ENDDO

                Tb_sizes(ib) = counter - 1

                IF(counter .NE. 1) THEN
                   ALLOCATE(Tb_prov(counter-1,Mesh%Nnodesperface))
                   Tb_prov = Tbprov_temp(1:counter-1,:)

                   ! Tb_prov_unique is allocated here
                   CALL UNIQUE_1D(RESHAPE(Tb_prov, [SIZE(Tb_prov,1)*SIZE(Tb_prov,2)]), Tb_prov_unique)

                   DO i = 1, SIZE(Tb_prov_unique)
                      DO j = 1, SIZE(nodes)
                         IF(nodes(j) .EQ. Tb_prov_unique(i)) THEN
                            DO ii = 1, SIZE(Tb_prov,1)
                               DO jj = 1, SIZE(Tb_prov,2)
                                  IF(Tb_prov(ii, jj) .EQ. Tb_prov_unique(i)) THEN
                                     Tb_prov(ii, jj) = j
                                  ENDIF
                               ENDDO
                            ENDDO
                            EXIT
                         ENDIF
                      ENDDO

                      IF(j .EQ. SIZE(nodes)+1) THEN
                         IF(verbose) THEN
                            WRITE(*,*) "Line was cut too close to boundary. Retrying."
                         ENDIF
                         redo = .TRUE.
                         EXIT
                      ENDIF
                   ENDDO

                   DEALLOCATE(Tb_prov_unique)

                   IF(redo) THEN
                      EXIT
                   ENDIF

                   Tb_loc(offset+1:offset+SIZE(Tb_prov,1),:) = Tb_prov
                   boundaryFlag_loc(offset+1:offset+SIZE(Tb_prov,1)) = unique_boundaryFlag(ib)
                   offset = offset + SIZE(Tb_prov,1)
                   Tb_sizes(ib) = SIZE(Tb_prov,1)
                   DEALLOCATE(Tb_prov)

                ENDIF
                DEALLOCATE(Tb_bound)
                DEALLOCATE(Tbprov_temp)

             ENDDO

#ifdef PARALL
             ! Use MPI_Allreduce to check if any process encountered the exit condition
             CALL MPI_Allreduce(MPI_IN_PLACE, redo, 1, MPI_LOGICAL, MPI_LOR, MPI_COMM_WORLD, ierr)
#endif
             IF (redo .AND. use_metis) ERROR STOP 'METIS partition has invalid boundary connectivity'
             ! if redo rotate the mesh
             IF(redo) THEN
                X(:,1) = X(:,1) - xcenter
                X(:,2) = X(:,2) - ycenter
                RotMat(1,1) = COS(5.*pi_loc/180.)
                RotMat(1,2) = -SIN(5.*pi_loc/180.)
                RotMat(2,1) = SIN(5.*pi_loc/180.)
                RotMat(2,2) = COS(5.*pi_loc/180.)
                X = TRANSPOSE(MATMUL(RotMat,TRANSPOSE(X)))
                X(:,1) = X(:,1) + xcenter
                X(:,2) = X(:,2) + ycenter
                angle = angle + 5.
             ENDIF

             ! if redo rotate deallocate all allocated structures
             IF(redo) THEN

                DEALLOCATE(loc2glob_fa)
                DEALLOCATE(intfaces)
                DEALLOCATE(extfaces)
                DEALLOCATE(reptFaces)
                DEALLOCATE(Tfix)
                DEALLOCATE(Tprov)
                DEALLOCATE(Xprov)
                DEALLOCATE(nodes)
                DEALLOCATE(loc2glob_el)
                DEALLOCATE(mapTfix)
                DEALLOCATE(invmap)
                DEALLOCATE(nodesfix)
                DEALLOCATE(faceglo)

#ifndef PARALL
                DO i = 1, it
                   DEALLOCATE(M(i)%ghostElems)
                   DEALLOCATE(M(i)%intfaces_loc)
                   DEALLOCATE(M(i)%extfaces_loc)
                ENDDO
#else

                DEALLOCATE(M(it)%ghostElems)
                DEALLOCATE(M(it)%intfaces_loc)
                DEALLOCATE(M(it)%extfaces_loc)
#endif


#ifndef PARALL
                DO i = 1, it-1
#else
                   DO i = it, it
#endif
                      IF(ALLOCATED(M(i)%loc2glob_fa))  DEALLOCATE(M(i)%loc2glob_fa)
                      IF(ALLOCATED(M(i)%reptFaces))    DEALLOCATE(M(i)%reptFaces)
                      IF(ALLOCATED(M(i)%TT))           DEALLOCATE(M(i)%TT)
                      IF(ALLOCATED(M(i)%XX))           DEALLOCATE(M(i)%XX)
                      IF(ALLOCATED(M(i)%loc2glob_no))  DEALLOCATE(M(i)%loc2glob_no)
                      IF(ALLOCATED(M(i)%loc2glob_el))  DEALLOCATE(M(i)%loc2glob_el)
                      IF(ALLOCATED(M(i)%Tb))           DEALLOCATE(M(i)%Tb)
                      IF(ALLOCATED(M(i)%boundaryFlag)) DEALLOCATE(M(i)%boundaryFlag)
                      IF(ALLOCATED(M(i)%Tb_sizes))     DEALLOCATE(M(i)%Tb_sizes)
                   ENDDO


                   IF(ALLOCATED(Tb_bound)) DEALLOCATE(Tb_bound)
                   IF(ALLOCATED(Tbprov_temp)) DEALLOCATE(Tbprov_temp)
                   IF(ALLOCATED(Tb_prov)) DEALLOCATE(Tb_prov)
                   IF(ALLOCATED(Tb_loc)) DEALLOCATE(Tb_loc)
                   IF(ALLOCATED(boundaryFlag_loc)) DEALLOCATE(boundaryFlag_loc)
                   EXIT
                ENDIF

                ! store subdivision
                ALLOCATE(M(it)%loc2glob_fa(SIZE(loc2glob_fa)))
                ALLOCATE(M(it)%reptFaces(SIZE(reptFaces)))
                ALLOCATE(M(it)%TT(SIZE(Tfix,1),SIZE(Tfix,2)))
                ALLOCATE(M(it)%XX(SIZE(Xprov,1),SIZE(Xprov,2)))
                ALLOCATE(M(it)%loc2glob_no(SIZE(nodes)))
                ALLOCATE(M(it)%loc2glob_el(SIZE(loc2glob_el)))
                ALLOCATE(M(it)%Tb(SUM(Tb_sizes),SIZE(Tb_loc,2)))
                ALLOCATE(M(it)%boundaryFlag(SUM(Tb_sizes)))
                ALLOCATE(M(it)%Tb_sizes(SIZE(Tb_sizes)))

                M(it)%Loc2Glob_fa   = loc2glob_fa
                M(it)%ReptFaces     = reptFaces
                M(it)%TT            = Tfix
                M(it)%XX            = Xprov
                M(it)%loc2glob_no   = nodes
                M(it)%loc2glob_el   = loc2glob_el
                M(it)%intfaces_loc  = intfaces
                M(it)%extfaces_loc  = extfaces
                M(it)%Tb            = Tb_loc(1:offset,:)
                M(it)%boundaryFlag  = boundaryFlag_loc(1:offset)
                M(it)%Tb_sizes      = Tb_sizes
                M(it)%Nfaces        = SIZE(intfaces,1) + SIZE(extfaces,1)
                M(it)%Nintfaces     = SIZE(intfaces,1)
                M(it)%Ndim          = SIZE(M(it)%XX,2)
                M(it)%Nnodes        = SIZE(M(it)%XX,1)
                M(it)%Nelems        = SIZE(M(it)%TT,1)
                M(it)%Nnodesperelem = SIZE(M(it)%TT,2)

                IF(ALLOCATED(loc2glob_fa)) DEALLOCATE(loc2glob_fa)
                IF(ALLOCATED(Tb_loc)) DEALLOCATE(Tb_loc)
                IF(ALLOCATED(intfaces)) DEALLOCATE(intfaces)
                IF(ALLOCATED(extfaces)) DEALLOCATE(extfaces)
                IF(ALLOCATED(reptFaces)) DEALLOCATE(reptFaces)
                IF(ALLOCATED(Tfix)) DEALLOCATE(Tfix)
                IF(ALLOCATED(Tprov)) DEALLOCATE(Tprov)
                IF(ALLOCATED(Xprov)) DEALLOCATE(Xprov)
                IF(ALLOCATED(nodes)) DEALLOCATE(nodes)
                IF(ALLOCATED(loc2glob_el)) DEALLOCATE(loc2glob_el)
                IF(ALLOCATED(mapTfix)) DEALLOCATE(mapTfix)
                IF(ALLOCATED(invmap)) DEALLOCATE(invmap)
                IF(ALLOCATED(nodesfix)) DEALLOCATE(nodesfix)
                IF(ALLOCATED(faceglo)) DEALLOCATE(faceglo)
                IF(ALLOCATED(boundaryFlag_loc)) DEALLOCATE(boundaryFlag_loc)

             ENDDO
          ENDDO

          ! Boundary connectivity for the overlapping faces

          SELECT CASE (refElPol%elemType)
          CASE (0) !triangle
             Efaces = RESHAPE((/1, 2, 3, 2, 3, 1/), (/refElPol%Nfaces, refElPol%Nfacenodeslin/))
          CASE (1) !quadrilaterals
             Efaces = RESHAPE((/1, 2, 3, 4, 2, 3, 4, 1/), (/refElPol%Nfaces, refElPol%Nfacenodeslin/))
          CASE (2) !thetrahedra
             !            Efaces = computeNodesFacesTetra(1);
          CASE (3) !hexahedra
             !        Efaces = computeNodesFacesHexa(1);
          END SELECT

#ifndef PARALL
          DO it = 1, nDiv
#else
             DO it = MPIvar%glob_id+1, MPIvar%glob_id+1
#endif
                IF(verbose) THEN
                   WRITE(*,*) "Division: ", it
                ENDIF

                ALLOCATE(Tp(SIZE(M(it)%TT,1),SIZE(M(it)%TT,2)))
                ALLOCATE(loc2glob_fa(SIZE(M(it)%loc2glob_fa)))
                ALLOCATE(loc2glob_el(SIZE(M(it)%loc2glob_el)))
                ALLOCATE(GhostFaces(M(it)%Nfaces))
                ALLOCATE(extfaces(SIZE(M(it)%extfaces_loc,1),SIZE(M(it)%extfaces_loc,2)))

                Tp          = M(it)%TT
                loc2glob_fa = M(it)%loc2glob_fa
                loc2glob_el = M(it)%loc2glob_el
                ghostFaces  = 0
                extfaces    = M(it)%extfaces_loc

                ALLOCATE(T_con(SIZE(Tp,1),SIZE(refElPol%Face_nodes,2)))
                ALLOCATE(flipFace(SIZE(Tp,1)))
                ALLOCATE(mapextf(SIZE(extFaces,1)))

                T_con = 0
                flipFace = 0
                mapextf = 0
                clg = 0

                DO j = 1, SIZE(loc2glob_fa)
                   IF(loc2glob_fa(j) .EQ. 0) THEN
                      clg = j
                      EXIT
                   ENDIF
                ENDDO


                counter = 1
                DO ifa = 1, SIZE(extFaces,1)
                   iel = extFaces(ifa,1);
                   iface = extFaces(ifa,2);
                   n1 = Tp(iel,Efaces(iface,1));
                   n2 = Tp(iel,Efaces(iface,2));
                   check = .TRUE.
                   s = 0

                   DO ib = 1, n_boundaries

                      IF(M(it)%Tb_sizes(ib) .NE. 0) THEN
                         ALLOCATE(Tb_bound(M(it)%Tb_sizes(ib), Mesh%Nnodesperface))
                         Tb_bound = M(it)%Tb(s+1:s+M(it)%Tb_sizes(ib),:)

                         IF(ANY(Tb_bound .EQ. n1) .AND. ANY(Tb_bound .EQ. n2)) THEN

                            DO j = 1, SIZE(Tb_bound,1)
                               IF((n1 .EQ. Tb_bound(j,1)) .AND. (n2 .EQ. Tb_bound(j,SIZE(Tb_bound,2)))) THEN
                                  mapextf(ifa) = j+s
                                  check = .FALSE.
                                  EXIT
                               ELSEIF((n2 .EQ. Tb_bound(j,1)) .AND. (n1 .EQ. Tb_bound(j,SIZE(Tb_bound,2)))) THEN
                                  mapextf(ifa) = j+s
                                  check = .FALSE.
                                  EXIT
                               ENDIF

                               IF(j .EQ. (SIZE(Tb_bound,1)+1)) THEN
                                  WRITE(*,*) "Strange."
                                  STOP
                               ENDIF
                            ENDDO
                         ENDIF
                         s = s + M(it)%Tb_sizes(ib)
                         DEALLOCATE(Tb_bound)
                      ENDIF
                   ENDDO

                   IF (check) THEN
                      T_CON(counter,:) = Tp(iel,refElPol%Face_nodes(iface,:))
                      mapextf(ifa) = counter+s
                      ghostFaces(counter+s+M(it)%Nintfaces) = 1

                      b1 = 0
                      b2 = 0
                      DO j = 1, SIZE(intFaces_Glob,1)
                         IF ((loc2glob_el(iel) .EQ. intFaces_Glob(j,1)) .AND. (iface .EQ. intFaces_Glob(j,2))) THEN
                            b1 = j
                         ENDIF
                         IF ((loc2glob_el(iel) .EQ. intFaces_Glob(j,3)) .AND. (iface .EQ. intFaces_Glob(j,4))) THEN
                            b2 = j
                         ENDIF
                      ENDDO

                      IF (b1 .NE. 0) THEN
                         loc2glob_fa(clg) = b1
                         IF (b2 .NE. 0) THEN
                            WRITE(*,*) "That is strange. STOP."
                            STOP
                         ENDIF
                         IF (loc2glob_el(iel) .GT. intFaces_Glob(b1,3)) THEN
                            flipFace(counter) = 1
                         ENDIF
                      ELSEIF (b2 .NE. 0) THEN
                         loc2glob_fa(clg) = b2
                         IF (loc2glob_el(iel) .GT. intFaces_Glob(b2,1)) THEN
                            flipFace(counter)=1
                         ENDIF
                      ELSE
                         WRITE(*,*) "That is very strange. STOP."
                         STOP
                      ENDIF

                      counter = counter + 1
                      clg = clg + 1
                   ENDIF
                ENDDO

                ! little check
                IF (ANY(mapextf .EQ. 0)) THEN
                   WRITE(*,*) "Error in mapextf. STOP."
                   STOP
                ENDIF

                ! watch out
                CALL UNIQUE_1D(mapextf, mapextf_unique)
                IF(SIZE(mapextf_unique) .NE. MAXVAL(mapextf)) THEN
                   WRITE(*,*) "Error in mapextf. STOP."
                   STOP
                ENDIF
                DO j = 1, SIZE(mapextf_unique)
                   IF(mapextf_unique(j) .NE. j) THEN
                      WRITE(*,*) "Error in mapextf. STOP."
                      STOP
                   ENDIF
                ENDDO

                ALLOCATE(M(it)%TTb_CON(counter-1,Mesh%Nnodesperface))
                ALLOCATE(M(it)%ghostFlp(counter-1))
                ALLOCATE(M(it)%ghostFaces(M(it)%Nfaces))
                ALLOCATE(M(it)%mapextfa_loc(SIZE(mapextf)))

                M(it)%TTb_CON         = T_CON(1:counter-1,:)
                M(it)%ghostFlp        = flipFace(1:counter-1)
                M(it)%loc2glob_fa     = loc2glob_fa
                M(it)%mapextfa_loc    = mapextf
                M(it)%ghostFaces      = ghostFaces

                DEALLOCATE(T_CON)
                DEALLOCATE(flipFace)
                DEALLOCATE(mapextf)
                DEALLOCATE(ghostFaces)
                DEALLOCATE(loc2glob_fa)
                DEALLOCATE(loc2glob_el)
                DEALLOCATE(mapextf_unique)
                DEALLOCATE(Tp)
                DEALLOCATE(extfaces)

             ENDDO

             !  Find multiple occurrence of the same face across various processes, this part needs to be run un serial
             IF(verbose) THEN
                IF(MPIvar%glob_id .EQ. 0) THEN
                   WRITE(*,*) "Find multiple occurrence of the same face across various processes"
                ENDIF
             ENDIF

             ALLOCATE(checkFaces(Nfaces))
             checkFaces = 0

#ifndef PARALL
             DO it = 1, ndiv
#else

                DO it = MPIvar%glob_id+1, MPIvar%glob_id+1

                   IF(MPIvar%glob_id .NE. 0) THEN
                      CALL MPI_Recv(checkFaces, Nfaces, MPI_INTEGER, MPIvar%glob_id-1, 0, MPI_COMM_WORLD, MPI_STATUS_IGNORE, ierr)
                   ENDIF

#endif
                   IF(verbose) THEN
                      WRITE(*,*) "Division: ", it
                   ENDIF

                   ALLOCATE(loc2glob_faces(M(it)%Nintfaces,5))
                   ALLOCATE(indices(n_int_faces))
                   indices = 0
                   loc2glob_faces = 0

                   loc2glob_faces(:,1) = M(it)%loc2glob_el(M(it)%intfaces_loc(:,1))
                   loc2glob_faces(:,2) = M(it)%intfaces_loc(:,2)
                   loc2glob_faces(:,3) = M(it)%loc2glob_el(M(it)%intfaces_loc(:,3))
                   loc2glob_faces(:,4) = M(it)%intfaces_loc(:,4)
                   loc2glob_faces(:,5) = M(it)%intfaces_loc(:,5)

                   ! interior faces
                   DO i = 1, n_int_faces
                      DO j = 1, M(it)%Nintfaces
                         IF(ALL(intFaces_Glob(i,:) .EQ. loc2glob_faces(j,:))) THEN
                            indices(i) = j
                            EXIT
                         ENDIF
                      ENDDO
                   ENDDO

                   DO i = 1, SIZE(indices)
                      IF(indices(i) .NE. 0) THEN
                         M(it)%reptFaces(indices(i)) = checkFaces(i)
                         checkFaces(i) = 1
                      ENDIF
                   ENDDO


                   DEALLOCATE(loc2glob_faces)
                   DEALLOCATE(indices)
                   ALLOCATE(loc2glob_faces(M(it)%NextFaces,2))
                   ALLOCATE(indices(n_ext_faces))
                   loc2glob_faces = 0
                   indices = 0

                   ! what is this 2??
                   loc2glob_faces(:,1) = M(it)%loc2glob_el(M(it)%extfaces_loc(:,1))
                   loc2glob_faces(:,2) = M(it)%extfaces_loc(:,2)

                   ! exterior faces
                   DO i = 1, n_ext_faces
                      DO j = 1, M(it)%NextFaces
                         IF(ALL(extFaces_Glob(i,:) .EQ. loc2glob_faces(j,:))) THEN
                            indices(i) = j
                            EXIT
                         ENDIF
                      ENDDO
                   ENDDO


                   DO i = 1, SIZE(indices)
                      IF(indices(i) .NE. 0) THEN
                         M(it)%reptFaces(M(it)%Nintfaces+indices(i)) = checkFaces(n_int_faces+i)
                         checkFaces(n_int_faces+i) = 1
                      ENDIF
                   ENDDO

                   DEALLOCATE(loc2glob_faces)
                   DEALLOCATE(indices)

                   ALLOCATE(auxext(M(it)%Nextfaces))
                   auxext = 0
                   ! Change order in exterior faces
                   counter = 1
                   DO i = M(it)%Nintfaces+1,M(it)%Nfaces
                      auxext(counter) = M(it)%reptFaces(i)
                      counter = counter + 1
                   ENDDO

                   counter = 1
                   DO i = M(it)%Nintfaces+1,M(it)%Nfaces
                      auxext(M(it)%mapextfa_loc(counter)) = M(it)%reptFaces(i)
                      counter = counter + 1
                   ENDDO

                   counter = 1
                   DO i = M(it)%Nintfaces+1,M(it)%Nfaces
                      M(it)%reptFaces(i) = auxext(counter)
                      counter = counter + 1
                   ENDDO

                   DO i = 1, M(it)%Nfaces
                      IF(M(it)%reptFaces(i) .EQ. 1) THEN
                         M(it)%ghostFaces(i) = 1
                      ENDIF
                   ENDDO

                   DEALLOCATE(auxext)

                   ! count the number of ghost faces
                   counter = 0
                   DO i = 1, M(it)%Nfaces
                      IF (M(it)%ghostFaces(i) .EQ. 1) THEN
                         counter = counter + 1
                      ENDIF
                   ENDDO

                   ALLOCATE(auxflp(counter))
                   auxflp = 0
                   ! fix flipFaces dimension

                   s = 1
                   DO i = counter - SIZE(M(it)%ghostFlp) + 1, counter
                      auxflp(i) = M(it)%ghostFlp(s)
                      s = s + 1
                   ENDDO
                   M(it)%ghostFlp = auxflp

                   DEALLOCATE(auxflp)

#ifdef PARALL
                   IF(MPIvar%glob_id .NE. nDiv-1) THEN
                      CALL MPI_Send(checkFaces, Nfaces, MPI_INTEGER, MPIvar%glob_id+1, 0, MPI_COMM_WORLD, ierr)
                   ENDIF
#endif
                ENDDO


#ifdef PARALL
                ! before sending make sure all processes have finished
                CALL MPI_Barrier(MPI_COMM_WORLD, ierr)
                ! Share element IDs to locate ghost elements.
                DO it = 1, nDiv
                   IF (MPIvar%glob_id+1 .EQ. it) THEN
                      ! If we are the root process, send our data to everyone
                      DO i = 0, MPIvar%glob_size-1
                         IF (i .NE. MPIvar%glob_id) THEN
                            n = SIZE(M(it)%Loc2Glob_el)
                            CALL MPI_Send(n, 1, MPI_INT, i, 0, MPI_COMM_WORLD, ierr)
                            CALL MPI_Send(M(it)%Loc2Glob_el, SIZE(M(it)%Loc2Glob_el), MPI_INTEGER, i, 0, MPI_COMM_WORLD, ierr)
                         ENDIF
                      ENDDO
                   ELSE
                      ! If we are a receiver process, receive the data from the root (it-th process)
                      CALL MPI_Recv(n, 1, MPI_INT, it-1, 0, MPI_COMM_WORLD, MPI_STATUS_IGNORE, ierr)
                      ALLOCATE(M(it)%Loc2Glob_el(n))
                      CALL MPI_Recv(M(it)%Loc2Glob_el, SIZE(M(it)%Loc2Glob_el), MPI_INTEGER, it-1, 0, MPI_COMM_WORLD, MPI_STATUS_IGNORE, ierr)
                   ENDIF
                ENDDO
                CALL MPI_Barrier(MPI_COMM_WORLD, ierr)
#endif

                ! Create structure for the communications
                IF(verbose) THEN
                   IF(MPIvar%glob_id .EQ. 0) THEN
                      WRITE(*,*) "Create structure for the communications"
                   ENDIF
                ENDIF

#ifndef PARALL
                DO it = 1, nDiv
#else
                   DO it = MPIvar%glob_id+1, MPIvar%glob_id+1
#endif
                      IF(verbose) THEN
                         WRITE(*,*) "Division: ", it
                      ENDIF

                      ! Elements
                      n = COUNT(M(it)%ghostElems .EQ. 1)

                      IF(n .EQ. 0) THEN
                         ALLOCATE(M(it)%GhelsPro(1))
                         ALLOCATE(M(it)%GhelsLoc(1))
                         M(it)%GhelsPro = -1
                         M(it)%GhelsLoc = -1
                      ELSE
                         ALLOCATE(indices(n))
                         ALLOCATE(indices2(n))
                         ALLOCATE(M(it)%GhelsPro(n))
                         ALLOCATE(M(it)%GhelsLoc(n))
                         M(it)%GhelsPro = 0
                         M(it)%GhelsLoc = 0
                         indices = 0
                         indices2 = 0

                         counter = 1
                         DO i = 1, M(it)%Nelems
                            IF(M(it)%ghostElems(i) .EQ. 1) THEN
                               indices(counter) = i
                               counter = counter + 1
                            ENDIF
                         ENDDO

                         DO i = 1, nDiv
                            IF(i .EQ. it) CYCLE

                            indices2 = 0
                            DO j = 1, n
                               IF(indices(j) .NE. 0) THEN
                                  DO jj = 1, SIZE(M(i)%Loc2Glob_el)
                                     IF(M(it)%Loc2Glob_el(indices(j)) .EQ. M(i)%Loc2Glob_el(jj)) THEN
                                        indices2(j) = jj
                                        EXIT
                                     ENDIF
                                  ENDDO
                               ENDIF
                            ENDDO

                            DO j = 1, n
                               IF(indices2(j) .NE. 0) THEN
                                  M(it)%GhelsPro(j) = i
                                  M(it)%GhelsLoc(j) = indices2(j)
                               ENDIF
                            ENDDO


                         ENDDO
                         DEALLOCATE(indices2)
                         DEALLOCATE(indices)
                      ENDIF
                   ENDDO

#ifndef PARALL
                   DO it = 1, nDiv
#else
                      DO it = MPIvar%glob_id+1, MPIvar%glob_id+1
#endif

                         ! Merge Tb_CON with Tb
                         ALLOCATE(Tb_prov(SIZE(M(it)%Tb,1),SIZE(M(it)%Tb,2)))
                         ALLOCATE(boundaryFlag_loc(SIZE(M(it)%Tb,1)))

                         Tb_prov = M(it)%Tb
                         boundaryFlag_loc = M(it)%boundaryFlag

                         DEALLOCATE(M(it)%Tb)
                         DEALLOCATE(M(it)%boundaryFlag)

                         ALLOCATE(M(it)%Tb(SIZE(M(it)%TTb_CON,1)+SIZE(Tb_prov,1),SIZE(Tb_prov,2)))
                         ALLOCATE(M(it)%boundaryFlag(SIZE(M(it)%TTb_CON,1)+SIZE(Tb_prov,1)))

                         M(it)%Tb(1:SIZE(Tb_prov,1),:) = Tb_prov
                         M(it)%Tb(SIZE(Tb_prov,1)+1:SIZE(M(it)%Tb,1),:) = M(it)%TTb_CON
                         M(it)%boundaryFlag = 0
                         M(it)%boundaryFlag(1:SIZE(Tb_prov,1)) = boundaryFlag_loc

                         DEALLOCATE(Tb_prov)
                         DEALLOCATE(boundaryFlag_loc)
                      ENDDO


                      ! Rotate back the mesh
#ifndef PARALL
                      DO it = 1, nDiv
#else
                         DO it = MPIvar%glob_id+1, MPIvar%glob_id+1
#endif

                            IF(angle .GT. 1.e-12) THEN
                               M(it)%XX(:,1) = M(it)%XX(:,1) - xcenter
                               M(it)%XX(:,2) = M(it)%XX(:,2) - ycenter
                               RotMat(1,1) = COS((-angle)*pi_loc/180.)
                               RotMat(1,2) = -SIN((-angle)*pi_loc/180.)
                               RotMat(2,1) = SIN((-angle)*pi_loc/180.)
                               RotMat(2,2) = COS((-angle)*pi_loc/180.)
                               M(it)%XX = TRANSPOSE(MATMUL(RotMat,TRANSPOSE(M(it)%XX)))
                               M(it)%XX(:,1) = M(it)%XX(:,1) + xcenter
                               M(it)%XX(:,2) = M(it)%XX(:,2) + ycenter
                            ENDIF

                         ENDDO

#ifdef PARALL
                         CALL send_to_processes
#endif

#ifndef PARALL
                         ! free the structures
                         DO it = 1, nDiv
#else
                            DO it = MPIvar%glob_id+1, MPIvar%glob_id+1
#endif
                               DEALLOCATE(M(it)%TT)
                               DEALLOCATE(M(it)%XX)
                               DEALLOCATE(M(it)%intfaces_loc)
                               DEALLOCATE(M(it)%extfaces_loc)
                               DEALLOCATE(M(it)%TTb_CON)
                               DEALLOCATE(M(it)%Tb)
                               DEALLOCATE(M(it)%reptFaces)
                               DEALLOCATE(M(it)%ghostFaces)
                               DEALLOCATE(M(it)%ghostElems)
                               DEALLOCATE(M(it)%loc2glob_no)
                               DEALLOCATE(M(it)%ghostFlp)
                               DEALLOCATE(M(it)%mapextfa_loc)
                               DEALLOCATE(M(it)%Tb_sizes)
                               DEALLOCATE(M(it)%GhelsPro)
                               DEALLOCATE(M(it)%GhelsLoc)
                               DEALLOCATE(M(it)%loc2glob_fa)
                               DEALLOCATE(M(it)%boundaryFlag)

                            ENDDO

                            ! Element IDs are shared by all processes
                            DO it = 1, nDiv
                               DEALLOCATE(M(it)%loc2glob_el)
                            ENDDO

                            NULLIFY(intfaces_glob, extfaces_glob, T, TTb, boundaryFlag, X)


#ifdef PARALL
                          CONTAINS

                            SUBROUTINE send_to_processes
                              USE printutils

                              IMPLICIT NONE

                              INTEGER                          :: ierr
                              REAL*8                           :: xmin
                              CHARACTER(10)                    :: str
                              REAL*8                           :: tol = 1e-6
#ifdef TOR3D
                              INTEGER                          :: i
#endif
                              CALL free_mesh


                              Mesh%Nelems        = M(MPIvar%glob_id+1)%Nelems
                              Mesh%Nnodesperelem = M(MPIvar%glob_id+1)%Nnodesperelem
                              Mesh%Nnodesperface = M(MPIvar%glob_id+1)%Nnodesperface
                              Mesh%Nnodes        = M(MPIvar%glob_id+1)%Nnodes
                              Mesh%ndim          = M(MPIvar%glob_id+1)%ndim
                              Mesh%Nintfaces     = M(MPIvar%glob_id+1)%Nintfaces
                              Mesh%Nextfaces     = M(MPIvar%glob_id+1)%Nextfaces
                              Mesh%elemType      = M(MPIvar%glob_id+1)%elemType
                              Mesh%Nfaces        = M(MPIvar%glob_id+1)%Nfaces

                              ALLOCATE (Mesh%T(Mesh%Nelems, Mesh%Nnodesperelem))
                              ALLOCATE (Mesh%X(Mesh%Nnodes, Mesh%ndim ))
                              ALLOCATE (Mesh%Tb(Mesh%Nextfaces, Mesh%Nnodesperface))
                              ALLOCATE (Mesh%boundaryFlag(Mesh%Nextfaces))
                              ALLOCATE (Mesh%ghostFaces(Mesh%Nfaces))
                              ALLOCATE (Mesh%loc2glob_fa(Mesh%Nfaces))
                              ALLOCATE (Mesh%loc2glob_el(Mesh%Nelems))
                              ALLOCATE (Mesh%loc2glob_nodes(Mesh%Nnodes))
                              ALLOCATE (Mesh%ghostElems(Mesh%Nelems))
                              !ALLOCATE (Mesh%intFaces(Mesh%Nintfaces,Mesh%Nnodesperface))
                              !ALLOCATE (Mesh%extFaces(Mesh%Nextfaces,Mesh%Nnodesperface))


                              Mesh%T                = M(MPIvar%glob_id+1)%TT
                              Mesh%X                = M(MPIvar%glob_id+1)%XX
                              Mesh%Tb               = M(MPIvar%glob_id+1)%Tb
                              Mesh%boundaryFlag     = M(MPIvar%glob_id+1)%boundaryFlag
                              Mesh%ghostFaces       = M(MPIvar%glob_id+1)%ghostFaces
                              Mesh%ghostElems       = M(MPIvar%glob_id+1)%ghostElems
                              Mesh%loc2glob_fa      = M(MPIvar%glob_id+1)%loc2glob_fa
                              Mesh%loc2glob_el      = M(MPIvar%glob_id+1)%loc2glob_el
                              Mesh%loc2glob_nodes   = M(MPIvar%glob_id+1)%loc2glob_no
                              !Mesh%intFaces        = M(MPIvar%glob_id+1)%intfaces_loc
                              !Mesh%intFaces        = M(MPIvar%glob_id+1)%extfaces_loc

                              ! Find the number of ghost faces
                              Mesh%nghostfaces = SUM(Mesh%ghostFaces)
                              ! Find the number of ghost elements
                              Mesh%nghostElems = SUM(Mesh%ghostElems)

                              IF(Mesh%nghostfaces .EQ. 0) THEN
                                 ALLOCATE (Mesh%ghostflp(1))
                                 ALLOCATE (Mesh%ghostpro(1))
                                 ALLOCATE (Mesh%ghostloc(1))
                              ELSE
                                 ALLOCATE (Mesh%ghostflp(Mesh%nghostfaces))
                                 ALLOCATE (Mesh%ghostpro(Mesh%nghostfaces))
                                 ALLOCATE (Mesh%ghostloc(Mesh%nghostfaces))
                              ENDIF

                              IF(Mesh%nghostElems .EQ. 0) THEN
                                 ALLOCATE (Mesh%ghelspro(1))
                                 ALLOCATE (Mesh%ghelsloc(1))
                              ELSE
                                 ALLOCATE (Mesh%ghelspro(Mesh%nghostElems))
                                 ALLOCATE (Mesh%ghelsloc(Mesh%nghostElems))
                              ENDIF


                              ! Empty partitions keep a one-entry sentinel for communication.
                              Mesh%ghostflp = 0
                              IF (Mesh%nghostfaces > 0) Mesh%ghostflp = M(MPIvar%glob_id+1)%ghostflp
                              Mesh%ghostpro = -1
                              Mesh%ghostloc = -1
                              IF (Mesh%nghostElems > 0) THEN
                                 Mesh%ghelspro = M(MPIvar%glob_id+1)%ghelspro
                                 Mesh%ghelsloc = M(MPIvar%glob_id+1)%ghelsloc
                              ELSE
                                 Mesh%ghelspro = -1
                                 Mesh%ghelsloc = -1
                              ENDIF

#ifdef TOR3D
                              IF (MPIvar%ntor .GT. 1) THEN
                                 DO i = 1, SIZE(Mesh%ghelspro)
                                    IF (Mesh%ghelspro(i) .GT. -1) THEN
                                       Mesh%ghelsPro(i) = Mesh%ghelsPro(i) + (MPIvar%itor - 1)*MPIvar%npol
                                    END IF
                                 END DO
                              END IF

#endif
                              Mesh%Nextfaces_nogho = COUNT((Mesh%boundaryFlag .NE. 0) .AND. (Mesh%ghostFaces(Mesh%Nintfaces+1:SIZE(Mesh%ghostFaces)) .EQ. 0))
                              Mesh%Nintfaces_nogho = COUNT(Mesh%ghostFaces(1:Mesh%Nintfaces) .EQ. 0)
                              CALL MPI_ALLREDUCE(MAXVAL(Mesh%loc2glob_el), Mesh%Nel_glob, 1, MPI_INTEGER, MPI_MAX, MPI_COMM_WORLD, ierr)
                              CALL MPI_ALLREDUCE(MAXVAL(Mesh%loc2glob_fa), Mesh%Nfa_glob, 1, MPI_INTEGER, MPI_MAX, MPI_COMM_WORLD, ierr)
                              CALL MPI_ALLREDUCE(MAXVAL(Mesh%loc2glob_nodes), Mesh%Nno_glob, 1, MPI_INTEGER, MPI_MAX, MPI_COMM_WORLD, ierr)
                              CALL MPI_ALLREDUCE(Mesh%Nextfaces_nogho, Mesh%Nextfaces_glob, 1, MPI_INTEGER, MPI_SUM, MPI_COMM_WORLD, ierr)
                              CALL MPI_ALLREDUCE(Mesh%Nintfaces_nogho, Mesh%Nintfaces_glob, 1, MPI_INTEGER, MPI_SUM, MPI_COMM_WORLD, ierr)
                              !CALL MPI_ALLREDUCE(Mesh%ndir, Mesh%Ndir_glob, 1, MPI_INTEGER, MPI_SUM, MPI_COMM_WORLD, ierr)
                              CALL MPI_ALLREDUCE(Mesh%nghostfaces, Mesh%Ngho_glob, 1, MPI_INTEGER, MPI_SUM, MPI_COMM_WORLD, ierr)

                              xmin = MINVAL(Mesh%X(:,1))

                              CALL MPI_ALLREDUCE(MPI_IN_PLACE, xmin, 1, MPI_REAL8, MPI_MIN, MPI_COMM_WORLD, ierr)

                              ! Apply shift if axisymmetric case
                              IF ((switch%axisym .AND. switch%testcase .GE. 60 .AND. switch%testcase .LT. 80) .OR. (switch%axisym .AND. MINVAL(Mesh%X(:,1)) < tol)) THEN
                                 IF (MPIvar%glob_id .EQ. 0) THEN
                                    WRITE (6, *) "*** Applying translation in axisymmetric case!"
                                 ENDIF
                                 Mesh%X(:, 1) = Mesh%X(:, 1) + geom%R0
                              END IF

                              ! Apply length scale
                              Mesh%X = Mesh%X/phys%lscale

                              Mesh%xmax = MAXVAL(Mesh%X(:, 1))
                              Mesh%xmin = MINVAL(Mesh%X(:, 1))
                              Mesh%ymax = MAXVAL(Mesh%X(:, 2))
                              Mesh%ymin = MINVAL(Mesh%X(:, 2))

                              CALL MPI_ALLREDUCE(MPI_IN_PLACE, Mesh%xmax, 1, MPI_REAL8, MPI_MAX, MPI_COMM_WORLD, ierr)
                              CALL MPI_ALLREDUCE(MPI_IN_PLACE, Mesh%ymax, 1, MPI_REAL8, MPI_MAX, MPI_COMM_WORLD, ierr)
                              CALL MPI_ALLREDUCE(MPI_IN_PLACE, Mesh%xmin, 1, MPI_REAL8, MPI_MIN, MPI_COMM_WORLD, ierr)
                              CALL MPI_ALLREDUCE(MPI_IN_PLACE, Mesh%ymin, 1, MPI_REAL8, MPI_MIN, MPI_COMM_WORLD, ierr)

                              IF (utils%printint > 0) THEN
                                 IF (MPIvar%glob_id .EQ. 0) THEN
                                    IF (Mesh%elemType == 0) THEN
                                       WRITE (str, '(A)') 'triangles'
                                    ELSEIF (Mesh%elemType == 1) THEN
                                       WRITE (str, '(A)') 'quads'
                                    ELSEIF (Mesh%elemType == 2) THEN
                                       WRITE (str, '(A)') 'thetra'
                                    ELSEIF (Mesh%elemType == 3) THEN
                                       WRITE (str, '(A)') 'hexa'
                                    END IF
                                    WRITE (6, *) '*************************************************'
                                    WRITE (6, *) '*                    MESH                       *'
                                    WRITE (6, *) '*************************************************'
                                    WRITE (6, '(A,I18)') ' Number of dimensions:         ', Mesh%ndim
                                    WRITE (6, '(A,A34)') ' Element type: ', TRIM(str)
                                    WRITE (6, '(A,I18)') ' Number of elements:           ', Mesh%Nelems
                                    WRITE (6, '(A,I18)') ' Number of nodes:              ', Mesh%Nnodes
                                    WRITE (6, '(A,I18)') ' Number of nodes per element:  ', Mesh%Nnodesperelem
                                    WRITE (6, '(A,I18)') ' Number of nodes per face:     ', Mesh%Nnodesperface
                                    WRITE (6, '(A,I18)') ' Number of exterior faces:     ', Mesh%Nextfaces
                                    WRITE (6, *) ' '
                                    WRITE (6, *) ' '

                                    IF (utils%printint > 1) THEN
                                       WRITE (6, *) "Connectivity matrix T:"
                                       CALL displayMatrixInt(Mesh%T)
                                       WRITE (6, *) "Boundary connectivity matrix Tb:"
                                       CALL displayMatrixInt(Mesh%Tb)
                                    END IF
                                 ENDIF
                              ENDIF

                            ENDSUBROUTINE send_to_processes
#endif

                          ENDSUBROUTINE split_mesh

                        ENDMODULE domain_decomposition_module

SUBROUTINE HDG_mapping()
   USE globals
   USE LinearAlgebra, ONLY: mymatmul, solve_linear_system, solve_linear_system_sing
   USE MPI_OMP, ONLY: MPIvar, MPI_COMM_WORLD, MPI_Barrier

   IMPLICIT NONE
   INTEGER*4                    :: Ndim, N2d, neq, Np, Nfp, Nfe, i, ifa, iel, iel3, Nfg
   REAL*8, ALLOCATABLE          :: LL(:, :), UU(:, :), L0(:), U0(:)
   REAL*8, ALLOCATABLE          :: Auq_iAqq(:, :), Mu(:, :), Ml(:, :), Md(:), aux(:, :), auxAqq(:, :), auxAquUU(:, :)
   REAL*8, POINTER              :: iAqq(:, :) => NULL(), Aqu(:, :) => NULL(), Aql(:, :) => NULL()
   REAL*8, POINTER              :: Auq(:, :) => NULL(), Auu(:, :) => NULL(), Aul(:, :) => NULL()
   REAL*8, POINTER              :: Aql_dir(:) => NULL(), Aul_dir(:) => NULL(), f(:) => NULL()
#ifdef TOR3D
   INTEGER*4                    :: ind(refElPol%Nfaces, phys%neq*refElTor%Nfl), perm(refElTor%Nfl*phys%Neq)
   INTEGER*4                    :: j, Nfl, itor, Np1Dtor, Np1Dpol, Np2D, ntorloc
#else
   INTEGER*4                    :: ind(refElPol%Nfaces, phys%neq*Mesh%Nnodesperface)
   INTEGER*4                    :: perm(refElPol%Nfacenodes*phys%Neq)
#endif

   NULLIFY (iAqq, Aqu, Aql, Auq, Auu, Aul, Aql_dir, Aul_dir, f)

   IF (MPIvar%glob_id .EQ. 0) THEN
      IF (utils%printint > 1) THEN
         WRITE (6, *) '*************************************************'
         WRITE (6, *) '*            MAPPING                            *'
         WRITE (6, *) '*************************************************'
      END IF
   END IF

   IF (utils%timing) THEN
      CALL cpu_TIME(timing%tps1)
      CALL system_CLOCK(timing%cks1, timing%clock_rate1)
   END IF

   Neq = phys%neq
#ifdef TOR3D
   Ndim = 3                                               ! Number of dimensions
   N2D = Mesh%Nelems                                     ! Number elements in the 2D mesh
   Np2D = refElPol%Nnodes2D                               ! Number of nodes in the 2D elements
   Np1Dpol = refElPol%Nnodes1D                               ! Number of nodes in the 1D poloidal segments
   Np1Dtor = refElTor%Nnodes1D                               ! Number of nodes in the 1D toroidal segments
   Np = Np2D*refElTor%Nnodes1D                          ! Number of nodes for each 3D element
   Nfl = Np1Dpol*Np1Dtor                                 ! Number of nodes in the lateral faces
   Nfg = Np2D*2 + refElPol%Nfaces*Nfl                      ! Number of nodes in all the faces of a 3D element
   Nfe = refElPol%Nfaces                                 ! Number of faces in the 2D element
#else
   Ndim = 2
   N2D = Mesh%Nelems
   Np = Mesh%Nnodesperelem
   Nfe = refElPol%Nfaces
   Nfg = Mesh%Nnodesperface*Nfe
   Nfp = Mesh%Nnodesperface
#endif

#ifdef TOR3D
   ind = 0
   DO i = 1, Nfe
      DO j = 1, Nfl*Neq
         ind(i, j) = refElPol%Nnodes2D*Neq + Neq*Nfl*(i - 1) + j
      END DO
   END DO

   ! Set perm for flipping faces
   perm = 0
   CALL set_permutations(Np1Dpol, Np1Dtor, Neq, perm)
#else
   ! local assembly indexes
   ind = 0
   DO ifa = 1, Nfe
      ind(ifa, :) = neq*Nfp*(ifa - 1) + ((/(i, i=1, neq*Nfp)/))
   END DO

   ! Set perm for flipping faces
   perm = 0
   CALL set_permutations(Neq*Nfp, Neq, perm)
#endif

#ifdef TOR3D
#ifdef PARALL
   IF (MPIvar%ntor .GT. 1) THEN
      ntorloc = numer%ntor/MPIvar%ntor + 1
   ELSE
      ntorloc = numer%ntor
   END IF
#else
   ntorloc = numer%ntor
#endif
#endif

   !$OMP PARALLEL DEFAULT(SHARED) &
#ifdef TOR3D
   !$OMP PRIVATE(iel,itor,iel3,LL,UU,L0,U0,Auq_iAqq,Auu,Mu,Ml,Md,f,aux,auxAqq,auxAquUU,iAqq,Aqu,Aql,Auq,Aul,Aql_dir,Aul_dir,ifa)
#else
   !$OMP PRIVATE(iel,iel3,LL,UU,L0,U0,Auq_iAqq,Auu,Mu,Ml,Md,f,aux,auxAqq,auxAquUU,iAqq,Aqu,Aql,Auq,Aul,Aql_dir,Aul_dir,ifa)
#endif

   ALLOCATE (LL(Neq*Np*Ndim, Neq*Nfg))
   ALLOCATE (L0(Neq*Np*Ndim))
   ALLOCATE (UU(Neq*Np, Neq*Nfg))
   ALLOCATE (U0(Neq*Np))
#ifdef TOR3D
   ! work arrays of the dense products (2D uses map_element_structured)
   ALLOCATE (Auq_iAqq(Neq*Np, Neq*Ndim*Np))
   ALLOCATE (Ml(Neq*Np, Neq*Nfg))
   ALLOCATE (Mu(Neq*Np, Neq*Np))
   ALLOCATE (Md(Neq*Np))
   ALLOCATE (aux(Neq*Ndim*Np, Neq*Np))
   ALLOCATE (auxAqq(Neq*Ndim*Np, Neq*Ndim*Np))
   ALLOCATE (auxAquUU(Neq*Ndim*Np, Neq*Nfg))
#endif

   !*****************
   ! Loop in elements
   !*****************
#ifdef TOR3D
   !$OMP DO SCHEDULE(STATIC) &
#else
   !$OMP DO SCHEDULE(STATIC)
#endif

#ifdef TOR3D
   !$OMP COLLAPSE(2)
   DO itor = 1, ntorloc
#endif
      DO iel = 1, N2d

#ifdef TOR3D
         iel3 = (itor - 1)*N2d + iel
#else
         iel3 = iel
#endif
#ifndef TOR3D
         ! 2D: products with iAqq, Aqu, Aql done block by block (see map_element_structured)
         CALL map_element_structured(iel3, LL, UU, L0, U0)
#else
         iAqq => elmat%iAqq(:, :, iel3)
         Aqu => elmat%Aqu(:, :, iel3)
         Aql => elmat%Aql(:, :, iel3)
         Auq => elmat%Auq(:, :, iel3)
         Auu => elmat%Auu(:, :, iel3)
         Aul => elmat%Aul(:, :, iel3)
         Aql_dir => elmat%Aql_dir(:, iel3)
         Aul_dir => elmat%Aul_dir(:, iel3)
         f => elmat%S(:, iel3)

         ! Auq_iAqq=matmul(Auq,iAqq)
         CALL mymatmul(Auq, iAqq, Auq_iAqq)
         !call DGEMM('N','N',Neq*Np,Neq*Ndim*Np,Neq*Ndim*Np,1.,Auq,Neq*Np,Auq,Neq*Ndim*Np,1.,Auq_iAqq,Neq*Np)

         !Mu = Auu - matmul(Auq_iAqq, Aqu)
         CALL mymatmul(Auq_iAqq, Aqu, Mu)
         Mu = Auu - Mu

         !Ml = Aul - matmul(Auq_iAqq, Aql)
         CALL mymatmul(Auq_iAqq, Aql, Ml)
         Ml = Aul - Ml

         Md = f - (Aul_dir - MATMUL(Auq_iAqq, Aql_dir))
         CALL solve_linear_system(Mu, -Ml, UU)
         CALL solve_linear_system_sing(Mu, Md, U0)

         !auxAquUU = matmul(Aqu, UU) ! Avoid stack overflow
         CALL mymatmul(Aqu, UU, auxAquUU) ! Avoid stack overflow
         auxAquUU = auxAquUU + Aql

         !LL = -matmul(iAqq, auxAquUU)
         CALL mymatmul(iAqq, auxAquUU, LL)
         LL = -LL

         L0 = -MATMUL(iAqq, Aql_dir + (MATMUL(Aqu, U0)))
         NULLIFY (iAqq, Aqu, Aql, Auq, Aul, Aql_dir, Aul_dir, f)
#endif

         ! Flip the faces
         DO ifa = 1, refElPol%Nfaces
            IF (Mesh%flipface(iel, ifa)) THEN
               LL(:, ind(ifa, :)) = LL(:, ind(ifa, perm(:)))
               UU(:, ind(ifa, :)) = UU(:, ind(ifa, perm(:)))
            END IF
         END DO

         ! Store the mapping
         elMat%LL(:, :, iel3) = LL
         elMat%UU(:, :, iel3) = UU
         elMat%L0(:, iel3) = L0
         elMat%U0(:, iel3) = U0

      END DO
#ifdef TOR3D
   END DO
#endif

   !$OMP END DO
   DEALLOCATE (LL, UU, L0, U0)
#ifdef TOR3D
   DEALLOCATE (Auq_iAqq, Mu, Ml, Md, aux, auxAqq, auxAquUU)
#endif
   !$OMP END PARALLEL

   IF (utils%timing) THEN
      CALL cpu_TIME(timing%tpe1)
      CALL system_CLOCK(timing%cke1, timing%clock_rate1)
      timing%runtmap = timing%runtmap + (timing%cke1 - timing%cks1)/REAL(timing%clock_rate1)
      timing%cputmap = timing%cputmap + timing%tpe1 - timing%tps1
   END IF

CONTAINS

#ifdef TOR3D
   !*****************************************
   ! Set permutations for flipping faces
   !****************************************
   PURE SUBROUTINE set_permutations(Np1Dpol, Np1Dtor, Neq, perm)
      USE LinearAlgebra, ONLY: TensorSumInt
      INTEGER, INTENT(IN)       :: Np1Dpol, Np1Dtor, Neq
      INTEGER, INTENT(OUT)      :: perm(:)
      INTEGER                   :: i, j, k
      INTEGER                   :: temp_pol(Np1Dpol), temp_tor(Np1Dtor), aux(Np1Dpol, Np1Dtor)

      temp_pol = (/(i, i=1, Np1Dpol)/)
      temp_tor = Np1Dpol*((/(i, i=1, Np1Dtor)/) - 1)
      aux = TensorSumInt(temp_pol, temp_tor)
      DO j = 1, Np1Dtor
         DO i = 1, Np1Dpol
            DO k = 1, Neq
               perm((j - 1)*Np1Dpol*Neq + (i - 1)*Neq + k) = (aux(Np1Dpol - i + 1, j) - 1)*Neq + k
            END DO
         END DO
      END DO

   END SUBROUTINE set_permutations

#else

   !*****************************************
   ! Set permutations for flipping faces
   !****************************************
   !*****************************************
   ! Static condensation of one element, using the structure of the precomputed blocks
   ! (HDG_precalculatedfirstequation):
   !  - iAqq = inverse mass matrix Minv for each of the nc = Neq*Ndim gradient components
   !    (q index (a-1)*nc + c, a = node, c = component);
   !  - Aqu, Aql: gradient component c = k + (j-1)*Ndim couples only to equation j, through the same
   !    Np x Np block D_k (u index (b-1)*Neq + j) and Np x Nfg block E_k (trace index (g-1)*Neq + j) for all j.
   ! With H_k = Minv D_k and F_k = Minv E_k:
   !    Mu = Auu - Auq iAqq Aqu,  Ml = Aul - Auq iAqq Aql,  Md = S - Aul_dir + Auq iAqq Aql_dir
   !    UU = -Mu^-1 Ml,  U0 = Mu^-1 Md   (one LU factorization for both)
   !    LL = -iAqq (Aqu UU + Aql),  L0 = -iAqq (Aql_dir + Aqu U0)
   ! Same result as the dense products, about 5x fewer flops.
   !*****************************************
   SUBROUTINE map_element_structured(iel3, LL, UU, L0, U0)
      INTEGER*4, INTENT(IN)     :: iel3
      REAL*8, INTENT(OUT)       :: LL(:, :), UU(:, :), L0(:), U0(:)
      INTEGER                   :: nc, nU, nL, c, j, k, a, b, g, info
      INTEGER, ALLOCATABLE      :: ipiv(:)
      REAL*8, ALLOCATABLE       :: Minv(:, :), D(:, :, :), E(:, :, :), Hk(:, :, :), Fk(:, :, :)
      REAL*8, ALLOCATABLE       :: Mu(:, :), R(:, :), w(:), UUt(:, :), LLt(:, :)
      REAL*8                    :: s
      EXTERNAL DGEMM, DGEMV, DGETRF, DGETRS

      nc = Neq*Ndim
      nU = Neq*Np
      nL = Neq*Nfg
      ALLOCATE (Minv(Np, Np), D(Np, Np, Ndim), E(Np, Nfg, Ndim), Hk(Np, Np, Ndim), Fk(Np, Nfg, Ndim))
      ALLOCATE (Mu(nU, nU), R(nU, nL + 1), ipiv(nU), w(nc*Np), UUt(nL, nU), LLt(nL, nc*Np))

      ! blocks of equation 1 (identical for every equation)
      DO b = 1, Np
         DO a = 1, Np
            Minv(a, b) = elMat%iAqq((a - 1)*nc + 1, (b - 1)*nc + 1, iel3)
         END DO
      END DO
      DO k = 1, Ndim
         DO b = 1, Np
            DO a = 1, Np
               D(a, b, k) = elMat%Aqu((a - 1)*nc + k, (b - 1)*Neq + 1, iel3)
            END DO
         END DO
         DO g = 1, Nfg
            DO a = 1, Np
               E(a, g, k) = elMat%Aql((a - 1)*nc + k, (g - 1)*Neq + 1, iel3)
            END DO
         END DO
         CALL DGEMM('N', 'N', Np, Np, Np, 1.d0, Minv, Np, D(1, 1, k), Np, 0.d0, Hk(1, 1, k), Np)
         CALL DGEMM('N', 'N', Np, Nfg, Np, 1.d0, Minv, Np, E(1, 1, k), Np, 0.d0, Fk(1, 1, k), Np)
      END DO

      ! Mu = Auu - Auq iAqq Aqu ;  R(:, 1:nL) = -Ml = Auq iAqq Aql - Aul
      ! (columns of equation j have stride Neq, q columns of component c have stride nc: strided BLAS views)
      Mu = elMat%Auu(:, :, iel3)
      R(:, 1:nL) = -elMat%Aul(:, :, iel3)
      DO j = 1, Neq
         DO k = 1, Ndim
            c = k + (j - 1)*Ndim
            CALL DGEMM('N', 'N', nU, Np, Np, -1.d0, elMat%Auq(1, c, iel3), nc*nU, Hk(1, 1, k), Np, 1.d0, Mu(1, j), Neq*nU)
            CALL DGEMM('N', 'N', nU, Nfg, Np, 1.d0, elMat%Auq(1, c, iel3), nc*nU, Fk(1, 1, k), Np, 1.d0, R(1, j), Neq*nU)
         END DO
      END DO

      ! w = iAqq Aql_dir ;  R(:, nL+1) = Md = S - Aul_dir + Auq w
      CALL DGEMM('N', 'T', nc, Np, Np, 1.d0, elMat%Aql_dir(1, iel3), nc, Minv, Np, 0.d0, w, nc)
      R(:, nL + 1) = elMat%S(:, iel3) - elMat%Aul_dir(:, iel3)
      CALL DGEMV('N', nU, nc*Np, 1.d0, elMat%Auq(1, 1, iel3), nU, w, 1, 1.d0, R(1, nL + 1), 1)

      ! [UU, U0] = Mu^-1 [-Ml, Md]
      CALL DGETRF(nU, nU, Mu, nU, ipiv, info)
      IF (info .GT. 0) THEN
         WRITE (*, *) 'The diagonal element of the triangular factor of A,'
         WRITE (*, *) 'U(', info, ',', info, ') is zero, so that'
         WRITE (*, *) 'A is singular; the solution could not be computed.'
         STOP
      END IF
      CALL DGETRS('N', nU, nL + 1, Mu, nU, ipiv, R, nU, info)
      UU = R(:, 1:nL)
      U0 = R(:, nL + 1)

      ! LL = -iAqq (Aqu UU + Aql), built transposed: LL^T(:, c::nc) = -UU^T(:, j::Neq) H_k^T - (F_k^T on equation-j rows)
      UUt = TRANSPOSE(UU)
      DO j = 1, Neq
         DO k = 1, Ndim
            c = k + (j - 1)*Ndim
            CALL DGEMM('N', 'T', nL, Np, Np, -1.d0, UUt(1, j), Neq*nL, Hk(1, 1, k), Np, 0.d0, LLt(1, c), nc*nL)
            DO a = 1, Np
               DO g = 1, Nfg
                  LLt((g - 1)*Neq + j, (a - 1)*nc + c) = LLt((g - 1)*Neq + j, (a - 1)*nc + c) - Fk(a, g, k)
               END DO
            END DO
         END DO
      END DO
      LL = TRANSPOSE(LLt)

      ! L0 = -(w + iAqq Aqu U0)
      DO j = 1, Neq
         DO k = 1, Ndim
            c = k + (j - 1)*Ndim
            DO a = 1, Np
               s = 0.d0
               DO b = 1, Np
                  s = s + Hk(a, b, k)*U0((b - 1)*Neq + j)
               END DO
               L0((a - 1)*nc + c) = -(w((a - 1)*nc + c) + s)
            END DO
         END DO
      END DO

      DEALLOCATE (Minv, D, E, Hk, Fk, Mu, R, ipiv, w, UUt, LLt)
   END SUBROUTINE map_element_structured

   PURE SUBROUTINE set_permutations(n, m, perm)
      INTEGER*4, INTENT(IN)     :: n, m
      INTEGER*4, INTENT(OUT)    :: perm(:)
      INTEGER*4                 :: i
      INTEGER*4                 :: temp(m, n/m), templr(m, n/m)

      templr = 0
      temp = RESHAPE((/(i, i=1, n)/), (/m, n/m/))
      DO i = 1, n/m
         templr(:, i) = temp(:, n/m - i + 1)
      END DO
      perm = RESHAPE(templr, (/n/))

   END SUBROUTINE set_permutations
#endif
END SUBROUTINE HDG_mapping

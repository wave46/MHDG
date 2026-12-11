!************************************************************
! project: MHDG
! file: initialization.f90
! date: 03/01/2017
! Initialization of the physics depending on the model,of
! the elemental matrices,of the solution
!************************************************************
MODULE initialization
  USE globals
  USE printutils
  USE analytical, only: analytical_solution, analytical_gradient
  USE physics
  USE MPI_OMP
  USE LinearAlgebra, ONLY: col,tensorProduct,solve_linear_system
  USE magnetic_geometry_state, ONLY: magnetic_equilibrium, magnetic_geometry_cache


  IMPLICIT NONE
  PRIVATE :: initialize_gradient_fields
CONTAINS

  !*********************************************
  ! Initialization of the simulation parameters
  !*********************************************
  SUBROUTINE init_sim(nts,dt)

    INTEGER,INTENT(out) :: nts
    REAL,INTENT(out) :: dt

    CALL initPhys()
    IF (phys%initial_state%active .OR. ANY(phys%weak_boundary_state%active)) THEN
       IF (switch%testcase < 50) ERROR STOP 'Prescribed states are available for physical testcases (50 and above)'
       IF (simpar%model /= 'N-Gamma' .AND. simpar%model /= 'N-Gamma-Neutral' .AND. &
            INDEX(simpar%model, 'N-Gamma-Ti-Te') /= 1) &
            ERROR STOP 'Prescribed states require an NGamma or NGammaTiTe model'
    ENDIF
    IF (ALLOCATED(adapt%gradient_fields)) CALL initialize_gradient_fields(adapt%gradient_fields)

    ! the time is set to zero here but in case of a restart this value is
    ! overwritten by the loaded solution final time
    time%t = 0.
    IF (.NOT. time%legacy_input) time%t = time%t_start
    time%t_target = time%t

    ! time step is initialized to dt0.
    dt = time%dt0
    time%dt = dt
    time%dt_next = dt
    time%growth = Time_growth_history_type()

    ! time count
    time%it = 0
    time%ik = 0
    time%bdf_start_step = 0

    ! number of time step of the simulation: if it is a steady state simulation
    ! ndt is set to 1,otherwise the input value is used
    IF (.NOT. time%legacy_input) THEN
       nts = 16 ! Initial history capacity; physical stopping uses t_final.
    ELSEIF (switch%steady) THEN
       nts = 1
    ELSE
       nts = time%nts
    END IF

    ! Allocate and initialize time residual
    ALLOCATE (sol%tres(nts))
    ALLOCATE (sol%time(nts))
    sol%tres = 0.
    sol%time = 0.
    sol%Nt = 0
  END SUBROUTINE init_sim

  SUBROUTINE initialize_gradient_fields(fields)
    INTEGER, ALLOCATABLE, INTENT(INOUT) :: fields(:)
    INTEGER :: i

    IF (SIZE(fields)==0) THEN
       fields = [7,8] ! Ti, Te and neutral density when present
       IF (phys%idx_rhon_pv>0) fields = [fields,phys%idx_rhon_pv]
    ENDIF
    IF (ANY(fields<1) .OR. ANY(fields>phys%npv)) ERROR STOP 'Unknown gradient_fields entry for this model'
    DO i=2,SIZE(fields)
       IF (ANY(fields(:i-1)==fields(i))) ERROR STOP 'Duplicate gradient_fields entry'
    END DO
  END SUBROUTINE initialize_gradient_fields

  !*******************************************
  ! Initialization of the elemental matrices
  !*******************************************
  SUBROUTINE init_elmat
    INTEGER :: Neq,Ndim,Nel,Np,Nfg,Nf

#ifdef TOR3D
    INTEGER :: Ntorloc,N2d,Np1d,Np2d,Nfl
#endif

    Neq = phys%Neq                      ! N. of equations
#ifdef TOR3D
    Ndim = 3                             ! N. of dimensions
#ifdef PARALL
    IF (MPIvar%ntor .GT. 1) THEN
       ntorloc = numer%ntor/MPIvar%ntor + 1
    ELSE
       ntorloc = numer%ntor
    ENDIF
#else
    ntorloc = numer%ntor
#endif
    N2d = Mesh%Nelems                   ! N. of 2D elements
    Nel = N2d*ntorloc                   ! N. of 3D elements
    Np1d = refElTor%Nnodes1D             ! N. of nodes for each toroidal 1d element
    Np2d = refElPol%Nnodes2D             ! N. of nodes for each poloidal 2D element
    Np = Np2d*Np1d                     ! N. of nodes for each 3D element
    Nfl = refElPol%Nnodes1D*Np1d        ! N. of nodes in the lateral faces
    Nfg = Np2d*2 + refElPol%Nfaces*Nfl    ! N. of nodes in all the faces of a 3D element
    Nf = Mesh%Nfaces                   ! N. of faces in the 2D mesh
#else
    Ndim = 2
    Nel = Mesh%Nelems
    Np = refElPol%Nnodes2D
    Nf = refElPol%Nfaces
    Nfg = refElPol%Nfacenodes*Nf
#endif

    ALLOCATE (elmat%iAqq(Neq*Ndim*Np,Neq*Ndim*Np,Nel))
    ALLOCATE (elmat%Aqu(Neq*Ndim*Np,Neq*Np,Nel))
    ALLOCATE (elmat%Aql(Neq*Ndim*Np,Neq*Nfg,Nel))
    ALLOCATE (elmat%Auq(Neq*Np,Ndim*Neq*Np,Nel))
    ALLOCATE (elmat%Auu(Neq*Np,Neq*Np,Nel))
    ALLOCATE (elmat%Aul(Neq*Np,Neq*Nfg,Nel))
    ALLOCATE (elmat%Alq(Neq*Nfg,Neq*Ndim*Np,Nel))
    ALLOCATE (elmat%Alu(Neq*Nfg,Neq*Np,Nel))
    ALLOCATE (elmat%ALL(Neq*Nfg,Neq*Nfg,Nel))
    ALLOCATE (elmat%Aql_dir(Neq*Np*Ndim,Nel))
    ALLOCATE (elmat%Aul_dir(Neq*Np,Nel))
    ALLOCATE (elmat%S(Neq*Np,Nel))
    ALLOCATE (elmat%fH(Neq*Nfg,Nel))


    elmat%iAqq = 0.
    elmat%Aqu = 0.
    elmat%Aql = 0.
    elmat%Auq = 0.
    elmat%Auu = 0.
    elmat%Aul = 0.
    elmat%Alq = 0.
    elmat%Alu = 0.
    elmat%All = 0.
    elmat%Aql_dir = 0.
    elmat%Aul_dir = 0.
    elmat%S = 0.
    elmat%fh = 0.
    ALLOCATE (elmat%UU(Neq*Np,Neq*Nfg,Nel))
    ALLOCATE (elmat%U0(Neq*Np,Nel))
    ALLOCATE (elmat%LL(Neq*Np*Ndim,Neq*Nfg,Nel))
    ALLOCATE (elmat%L0(Neq*Np*Ndim,Nel))
    elmat%UU = 0.d0
    elmat%U0 = 0.d0
    elmat%LL = 0.d0
    elmat%L0 = 0.d0

  ENDSUBROUTINE init_elmat

  SUBROUTINE init_solve_timing
    USE globals
    timing%cputpre   =1.e-8
    timing%cputmap   =1.e-8
    timing%cputass   =1.e-8
    timing%cputbcd   =1.e-8
    timing%cputsol   =1.e-8
    timing%cputjac   =1.e-8
    timing%cputglb   =1.e-8
    timing%cputcom   =1.e-8
    timing%cputadapt =1.e-8

    timing%runtpre=1.e-8
    timing%runtmap=1.e-8
    timing%runtass=1.e-8
    timing%runtbcd=1.e-8
    timing%runtsol=1.e-8
    timing%runtjac=1.e-8
    timing%runtglb=1.e-8
    timing%runtcom=1.e-8
    timing%runtadapt=1.e-8

    timing%clstime1=1.e-8
    timing%clstime2=1.e-8
    timing%clstime3=1.e-8
    timing%clstime4=1.e-8
    timing%clstime5=1.e-8
    timing%clstime6=1.e-8

    timing%rlstime1=1.e-8
    timing%rlstime2=1.e-8
    timing%rlstime3=1.e-8
    timing%rlstime4=1.e-8
    timing%rlstime5=1.e-8
    timing%rlstime6=1.e-8
  END SUBROUTINE init_solve_timing

  !********************************
  ! Initialization of the solution
  !********************************
  SUBROUTINE init_sol
    INTEGER :: Neq,Nel,Ndim,Np,Nf,Nfg,sizeutilde,sizeu
    INTEGER :: Ngvo

#ifdef TOR3D
    INTEGER :: N2d, Nfl,Ntorloc,Np1d,Np2d
#endif

    IF (utils%printint > 0) THEN
       IF(MPIvar%glob_id .EQ. 0) THEN
          WRITE (6, *) '*************************************************'
          WRITE (6, *) '*            INITIALIZING SOLUTION              *'
          WRITE (6, *) '*************************************************'
       ENDIF
    END IF


    Neq = phys%Neq
#ifdef TOR3D
    Ndim = 3                             ! N. of dimensions
#ifdef PARALL
    IF (MPIvar%ntor .GT. 1) THEN
       ntorloc = numer%ntor/MPIvar%ntor + 1
    ELSE
       ntorloc = numer%ntor
    ENDIF
#else
    ntorloc = numer%ntor
#endif
    N2d = Mesh%Nelems                   ! N. of 2D elements
    Nel = N2d*ntorloc                   ! N. of 3D elements
    Np1d = refElTor%Nnodes1D             ! N. of nodes for each toroidal 1d element
    Np2d = refElPol%Nnodes2D             ! N. of nodes for each poloidal 2D element
    Np = Np2d*Np1d                     ! N. of nodes for each 3D element
    Nfl = refElPol%Nnodes1D*Np1d        ! N. of nodes in the lateral faces
    Nfg = Np2d*2 + refElPol%Nfaces*Nfl    ! N. of nodes in all the faces of a 3D element
    Nf = Mesh%Nfaces                   ! N. of faces in the 2D mesh
    sizeu = Neq*Nel*Np                    ! Size of u
    Ngvo = refElPol%Ngauss2d*refEltor%Ngauss1d
#ifdef PARALL
    IF (MPIvar%ntor .GT. 1) THEN
       sizeutilde = Neq*ntorloc*(Nfl*Nf + Np2d*N2d) + Neq*Np2d*N2d! Size of utilde
    ELSE
       sizeutilde = Neq*ntorloc*(Nfl*Nf + Np2d*N2d)! Size of utilde
    ENDIF
#else
    sizeutilde = Neq*ntorloc*(Nfl*Nf + Np2d*N2d)! Size of utilde
#endif
#else
    Ndim = 2
    Nel = Mesh%Nelems
    Np = refElPol%Nnodes2D
    Nf = refElPol%Nfaces
    Nfg = refElPol%Nfacenodes*Nf
    sizeu = Neq*Nel*Np
    sizeutilde = Neq*Mesh%Nfaces*Mesh%Nnodesperface
    Ngvo = refElPol%Ngauss2d
#endif

    ! Allocation of the solution vector
    ALLOCATE(sol%u(sizeu))
    ALLOCATE(sol%u_tilde(sizeutilde))
    ALLOCATE(sol%u_tilde0(sizeutilde))
    ALLOCATE(sol%q(sizeu*Ndim))
    sol%u = 0.
    sol%u_tilde = 0.
    sol%q = 0.
    sol%u_tilde0 = 0.

    IF (phys%initial_flux_gaussian_width > 0.d0) THEN
       CALL initialize_flux_gaussian()
    ELSE IF (phys%initial_state%active) THEN
       CALL initialize_prescribed_state()
    ELSE IF (switch%init == 1) THEN
       IF (MPIvar%glob_id == 0 .AND. utils%printint > 0) &
            WRITE (6, *) '*      Initializing analytical solution         *'
       CALL init_sol_analytic()
    ELSE IF (switch%init == 2) THEN
       IF (MPIvar%glob_id == 0 .AND. utils%printint > 0) &
            WRITE (6, *) '* Initializing the solution with L2 projection  *'
       CALL init_sol_l2proj()
    ELSE
       WRITE (6, *) 'Wrong initialization type. STOP.'
       STOP
    ENDIF
    ! Extract the face solution from the elemental one
    CALL extractFaceSolution()

  CONTAINS

    SUBROUTINE initialize_prescribed_state()
      REAL*8 :: state(1,Neq)
      INTEGER :: equation

      CALL prescribe_state(state, phys%initial_state)
      DO equation = 1, Neq
         sol%u(equation::Neq) = state(1,equation)
      END DO
    END SUBROUTINE initialize_prescribed_state

    SUBROUTINE initialize_flux_gaussian()
      TYPE(Prescribed_state) :: local_state
      REAL*8, ALLOCATABLE :: state(:,:), gradient(:,:,:)
      REAL*8 :: u(1,Neq), psi, dpsi_dr, dpsi_dz, span, scaled_flux, factor
      REAL*8 :: profile_gradient(2), derivative_wrt_log_profile(Neq), ion_thermal_energy
      INTEGER :: inode, iel, poloidal_element, local_node, first, nodes_per_poloidal_element

      IF (.NOT. magnetic_geometry_cache%is_initialized) &
           ERROR STOP 'INITIAL_STATE_LST: flux_gaussian_width requires a grid equilibrium with a magnetic axis and LCFS'

      span = magnetic_equilibrium%psi_lcfs - magnetic_equilibrium%psi_axis
      nodes_per_poloidal_element = refElPol%Nnodes2D
      ALLOCATE(state(Neq,Mesh%Nnodes), gradient(Ndim,Neq,Mesh%Nnodes))
      gradient = 0.d0

      DO inode = 1, Mesh%Nnodes
         CALL magnetic_equilibrium%evaluate_flux(Mesh%X(inode,1), Mesh%X(inode,2), psi, dpsi_dr, dpsi_dz)
         scaled_flux = ((psi - magnetic_equilibrium%psi_axis)/span)/phys%initial_flux_gaussian_width
         factor = EXP(-0.5d0*scaled_flux**2)
         IF (factor <= TINY(1.d0)) ERROR STOP 'INITIAL_STATE_LST: flux_gaussian_width is too small on this mesh'
         profile_gradient = -scaled_flux*([dpsi_dr,dpsi_dz]/span)/phys%initial_flux_gaussian_width

         local_state = phys%initial_state
         local_state%density = local_state%density*factor
         local_state%ion_temperature = local_state%ion_temperature*factor
         local_state%electron_temperature = local_state%electron_temperature*factor
         CALL prescribe_state(u, local_state)
         state(:,inode) = u(1,:)

         derivative_wrt_log_profile = 0.d0
         derivative_wrt_log_profile(1:2) = u(1,1:2)
#ifdef TEMPERATURE
         ! Ion kinetic energy follows density. The thermal energies follow density times temperature.
         ion_thermal_energy = local_state%density*1.5d0*phys%Mref*local_state%ion_temperature
         derivative_wrt_log_profile(3) = u(1,3) + ion_thermal_energy
         derivative_wrt_log_profile(4) = 2.d0*u(1,4)
#else
         IF (switch%logrho) derivative_wrt_log_profile(1) = 1.d0
#endif
         gradient(1:2,:,inode) = tensorProduct(profile_gradient, derivative_wrt_log_profile)
      END DO

      ! Use the same poloidal profile at every toroidal node of each prism.
      DO iel = 1, Nel
         poloidal_element = MOD(iel - 1, Mesh%Nelems) + 1
         DO local_node = 1, Np
            inode = Mesh%T(poloidal_element, MOD(local_node - 1, nodes_per_poloidal_element) + 1)
            first = ((iel - 1)*Np + local_node - 1)*Neq
            sol%u(first+1:first+Neq) = state(:,inode)
            sol%q(first*Ndim+1:(first+Neq)*Ndim) = RESHAPE(gradient(:,:,inode), [Ndim*Neq])
         END DO
      END DO
    END SUBROUTINE initialize_flux_gaussian
    !***********************************************************
    ! Initialization of the solution using the analytic solution
    !***********************************************************
    SUBROUTINE init_sol_analytic
      INTEGER             :: iel,i
      INTEGER             :: ind(Np)
      REAL*8              :: Xe(Mesh%Nnodesperelem,Mesh%Ndim)
      REAL*8              :: ue(Np,Neq)
      REAL*8,ALLOCATABLE  :: u(:,:)
      REAL*8,ALLOCATABLE  :: qx(:,:),qy(:,:),auxq(:,:)
      REAL*8              :: uex(Np,Neq),uey(Np,Neq)

#ifdef TOR3D
      INTEGER             :: iel3, itor,itorg
      REAL*8              :: htor,tel(refElTor%Nnodes1d), tdiv(numer%ntor + 1), uet(Np,Neq)
      REAL*8,ALLOCATABLE  :: qt(:,:)
#endif


      ALLOCATE (u(Nel*Np,phys%Neq))
      u = 0.
      ALLOCATE (qx(Nel*Np,phys%Neq))
      ALLOCATE (qy(Nel*Np,phys%Neq))
      ALLOCATE (auxq(Nel*Np*phys%Neq,Ndim))
      qx = 0.; qy = 0.
      auxq = 0.
#ifdef TOR3D
      ALLOCATE (qt(Nel*Np,phys%Neq))
      qt = 0.
#endif

#ifdef TOR3D

      !****************************************
      !          3D
      !****************************************
      htor = numer%tmax/numer%ntor
      tdiv = 0.
      DO i = 1,numer%ntor
         tdiv(i + 1) = i*htor
      END DO

      DO itor = 1,ntorloc
#ifdef PARALL
         itorg = itor + (MPIvar%itor - 1)*numer%ntor/MPIvar%ntor
         IF (itorg == numer%ntor + 1) itorg = 1
#else
         itorg = itor
#endif
         tel = tdiv(itorg) + 0.5*(refElTor%coord1d+1)*(tdiv(itorg + 1) - tdiv(itorg))
         DO iel = 1,Mesh%Nelems
            iel3 = (itor - 1)*N2d+iel
            ind = (iel3 - 1)*Np + (/(i,i=1,Np)/)
            Xe = Mesh%X(Mesh%T(iel,:),:)
            CALL analytical_solution(Xe(:,1),Xe(:,2),tel,ue)
            CALL analytical_gradient(Xe(:,1),Xe(:,2),tel,ue,uex,uey,uet)
            qx(ind,:) = uex
            qy(ind,:) = uey
            qt(ind,:) = uet
            u(ind,:) = ue
         END DO
      END DO
#else
      !****************************************
      !          2D
      !****************************************
      DO iel = 1,Mesh%Nelems

         ind = (iel - 1)*Np + (/(i,i=1,Np)/)
         Xe = Mesh%X(Mesh%T(iel,:),:)
         CALL analytical_solution(iel,Xe(:,1),Xe(:,2),ue)
         CALL analytical_gradient(Xe(:,1),Xe(:,2),ue,uex,uey)
         qx(ind,:) = uex
         qy(ind,:) = uey
         u(ind,:) = ue
      END DO
#endif

      !****************************************
      !          common
      !****************************************
      sol%u = RESHAPE(TRANSPOSE(u),(/Nel*Np*phys%Neq/))

      auxq(:,1) = RESHAPE(TRANSPOSE(qx),(/Nel*Np*phys%Neq/))
      auxq(:,2) = RESHAPE(TRANSPOSE(qy),(/Nel*Np*phys%Neq/))
#ifdef TOR3D
      auxq(:,3) = RESHAPE(TRANSPOSE(qt),(/Nel*Np*phys%Neq/))
#endif
      sol%q = RESHAPE(TRANSPOSE(auxq),(/Nel*Np*phys%Neq*Ndim/))
      DEALLOCATE (qx,qy,auxq)
#ifdef TOR3D
      DEALLOCATE (qt)
#endif
      DEALLOCATE (u)
    END SUBROUTINE init_sol_analytic

    !***********************************************************
    ! Initialization of the solution using an L2 projection
    !***********************************************************
    SUBROUTINE init_sol_l2proj
      REAL*8,ALLOCATABLE    :: u(:,:)
      REAL*8,ALLOCATABLE    :: qx(:,:),qy(:,:),auxq(:,:)

#ifdef TOR3D
      REAL*8, ALLOCATABLE   :: qt(:,:)
#else
      INTEGER               :: iel,i, g
      INTEGER               :: ind(Np)
      REAL*8                :: dvolu
      REAL*8                :: Xe(Mesh%Nnodesperelem,Mesh%Ndim), xyg(Ngvo,2)
      REAL*8                :: detJ(Ngvo), J11(Ngvo),J12(Ngvo), J21(Ngvo),J22(Ngvo), iJ21(Ngvo),iJ22(Ngvo), iJ11(Ngvo),iJ12(Ngvo)
      REAL*8                :: M(Np,Np),rhs_u(Np,Neq),rhs_ux(Np,Neq),rhs_uy(Np,Neq), ue(Np,Neq), uex(Np,Neq),uey(Np,Neq),ug(Ngvo,Neq),ugx(Ngvo,Neq),ugy(Ngvo,Neq)
      REAL*8,PARAMETER      :: tol = 1e-12
#endif
      ALLOCATE (u(Nel*Np,phys%Neq))
      u = 0.
      ALLOCATE (qx(Nel*Np,phys%Neq))
      ALLOCATE (qy(Nel*Np,phys%Neq))
      ALLOCATE (auxq(Nel*Np*phys%Neq,Ndim))
      qx = 0.; qy = 0.;auxq = 0.
#ifdef TOR3D
      ALLOCATE (qt(Nel*Np,phys%Neq))
      qt = 0.
#endif

#ifdef TOR3D
      WRITE(6,*) "Not coded yet"
      STOP
      !         !****************************************
      !         !          3D
      !         !****************************************
      !         htor = numer%tmax/numer%ntor
      !         tdiv = 0.
      !         DO i = 1,numer%ntor
      !            tdiv(i + 1) = i*htor
      !         END DO

      !         DO itor = 1,ntorloc
      !#ifdef PARALL
      !            itorg = itor + (MPIvar%itor - 1)*numer%ntor/MPIvar%ntor
      !            if (itorg == numer%ntor + 1) itorg = 1
      !#else
      !            itorg = itor
      !#endif
      !            tel = tdiv(itorg) + 0.5*(refElTor%coord1d+1)*(tdiv(itorg + 1) - tdiv(itorg))
      !            DO iel = 1,Mesh%Nelems
      !               iel3 = (itor - 1)*N2d+iel
      !               ind = (iel3 - 1)*Np + (/(i,i=1,Np)/)
      !               Xe = Mesh%X(Mesh%T(iel,:),:)
      !               CALL analytical_solution(Xe(:,1),Xe(:,2),tel,ue)
      !               CALL analytical_gradient(Xe(:,1),Xe(:,2),tel,ue,uex,uey,uet)
      !               qx(ind,:) = uex
      !               qy(ind,:) = uey
      !               qt(ind,:) = uet
      !               u(ind,:) = ue
      !            END DO
      !         END DO
#else
      !****************************************
      !          2D
      !****************************************
      DO iel = 1,Mesh%Nelems

         ind = (iel - 1)*Np + (/(i,i=1,Np)/)
         Xe = Mesh%X(Mesh%T(iel,:),:)
         J11 = MATMUL(refElPol%Nxi2D,Xe(:,1))                           ! ng x 1
         J12 = MATMUL(refElPol%Nxi2D,Xe(:,2))                           ! ng x 1
         J21 = MATMUL(refElPol%Neta2D,Xe(:,1))                          ! ng x 1
         J22 = MATMUL(refElPol%Neta2D,Xe(:,2))                          ! ng x 1
         detJ = J11*J22 - J21*J12                    ! determinant of the Jacobian
         iJ11 = J22/detJ
         iJ12 = -J12/detJ
         iJ21 = -J21/detJ
         iJ22 = J11/detJ

         ! Solution at Gauss points
         xyg = MATMUL(refElPol%N2D,Xe)
         CALL analytical_solution(iel,xyg(:,1),xyg(:,2),ug)
         CALL analytical_gradient(xyg(:,1),xyg(:,2),ug,ugx,ugy)


         ! Initialize mass matrix and rhs
         M=0.
         rhs_u=0.
         rhs_ux=0.
         rhs_uy=0.
         DO g=1,Ngvo


            IF (detJ(g) < tol) THEN
               error STOP "Negative jacobian"
            END IF

            ! Integration weight
            dvolu = refElPol%gauss_weights2D(g)*detJ(g)
            IF (switch%axisym) THEN
               dvolu = dvolu*xyg(g,1)
            END IF


            M = M + TensorProduct(refElPol%N2D(g,:),refElPol%N2D(g,:))*dvolu
            rhs_u = rhs_u+tensorProduct(refElPol%N2D(g,:),ug(g,:))*dvolu
            rhs_ux = rhs_ux+tensorProduct(refElPol%N2D(g,:),ugx(g,:))*dvolu
            rhs_uy = rhs_uy+tensorProduct(refElPol%N2D(g,:),ugy(g,:))*dvolu
         END DO
         CALL solve_linear_system(M,rhs_u,ue)
         CALL solve_linear_system(M,rhs_ux,uex)
         CALL solve_linear_system(M,rhs_uy,uey)
         qx(ind,:) = uex
         qy(ind,:) = uey
         u(ind,:) = ue
      END DO

#endif

      !****************************************
      !          common
      !****************************************
      sol%u = RESHAPE(TRANSPOSE(u),(/Nel*Np*phys%Neq/))

      auxq(:,1) = RESHAPE(TRANSPOSE(qx),(/Nel*Np*phys%Neq/))
      auxq(:,2) = RESHAPE(TRANSPOSE(qy),(/Nel*Np*phys%Neq/))
#ifdef TOR3D
      auxq(:,3) = RESHAPE(TRANSPOSE(qt),(/Nel*Np*phys%Neq/))
#endif
      sol%q = RESHAPE(TRANSPOSE(auxq),(/Nel*Np*phys%Neq*Ndim/))
      DEALLOCATE (qx,qy,auxq)
#ifdef TOR3D
      DEALLOCATE (qt)
#endif
      DEALLOCATE (u)
    ENDSUBROUTINE init_sol_l2proj


  ENDSUBROUTINE init_sol

  SUBROUTINE check_prescribed_state_boundaries()
    INTEGER :: tag

    ! Startup calls this with the full mesh on each rank, before partitioning.
    DO tag = 1, SIZE(phys%weak_boundary_state)
       IF (.NOT. phys%weak_boundary_state(tag)%active) CYCLE
       IF (ANY(Mesh%boundaryFlag == tag)) CYCLE
       IF (MPIvar%glob_id == 0) WRITE (6, '(A,I0)') 'BOUNDARY_STATE_LST - boundary tag absent from the mesh: ', tag
       STOP 1
    END DO
  END SUBROUTINE check_prescribed_state_boundaries

  SUBROUTINE prescribe_state(u, state)
    REAL*8, INTENT(OUT) :: u(:,:)
    TYPE(Prescribed_state), INTENT(IN) :: state
    REAL*8 :: primitive(1,phys%npv), conservative(1,phys%Neq)
    INTEGER :: equation

    primitive = 0.d0
    primitive(1,1) = state%density
    primitive(1,2) = state%parallel_velocity
#ifdef TEMPERATURE
    primitive(1,3) = 1.5d0*phys%Mref*state%ion_temperature + 0.5d0*state%parallel_velocity**2
    primitive(1,4) = 1.5d0*phys%Mref*state%electron_temperature
#endif
    IF (phys%idx_rhon_pv > 0) primitive(1,phys%idx_rhon_pv) = state%neutral_density
    IF (phys%idx_un_pv > 0) primitive(1,phys%idx_un_pv) = state%neutral_parallel_flux/state%neutral_density
    IF (phys%idx_k_pv > 0) primitive(1,phys%idx_k_pv) = state%k
    CALL phys2cons(primitive, conservative)
    DO equation = 1, phys%Neq
       u(:,equation) = conservative(1,equation)
    END DO
  END SUBROUTINE prescribe_state

  !***************************************************************
  ! Extract face solution: routine to define a nodal face solution
  ! equal to the elemental solution at face nodes
  !***************************************************************
#ifdef TOR3D
  SUBROUTINE extractFaceSolution
    INTEGER :: neq,Ne,Nf,Nfe,unkF,Np,N2d,Np2d,Nfl,iel,iElem,ifa,iFace,i,itor,ntorloc,nut
    INTEGER :: c,Np1Dpol,Np1Dtor,Nfdir,sh
    INTEGER :: ind_ue(refElTor%Nnodes3D),ind2(refElPol%Nnodes2D)
    INTEGER :: ind3(refElPol%Nnodes2D*refElTor%Nnodes1D),indl(refElPol%Nnodes1D*refElTor%Nnodes1D)
    REAL*8,ALLOCATABLE :: u(:,:),u_tilde(:,:)

    sol%u_tilde = 0.d0
    neq = phys%Neq
    N2D = Mesh%Nelems                  ! Number of 2D elements
    Np2D = refElPol%Nnodes2D            ! Number of nodes for each 2D element
#ifdef PARALL
    IF (MPIvar%ntor .GT. 1) THEN
       ntorloc = numer%ntor/MPIvar%ntor + 1
    ELSE
       ntorloc = numer%ntor
    ENDIF
#else
    ntorloc = numer%ntor
#endif
    Ne = N2D*ntorloc                  ! Number of 3D elements
    Nf = Mesh%Nfaces
    Np1Dpol = refElPol%Nnodes1D         ! Number of nodes in the 1D poloidal segments
    Np1Dtor = refElTor%Nnodes1D         ! Number of nodes in the 1D toroidal segments
    Nfl = Np1Dpol*Np1Dtor              ! Number of nodes in the lateral faces
    Nfe = refElPol%Nfaces
    unkF = Mesh%ukf
    Np = Np2D*refElTor%Nnodes1D       ! Number of nodes for each 3D element
#ifdef PARALL
    IF (MPIvar%ntor .GT. 1) THEN
       nut = ntorloc*(Nfl*Nf + Np2d*N2d) + Np2d*N2d ! Size of utilde per equation
    ELSE
       nut = ntorloc*(Nfl*Nf + Np2d*N2d) ! Size of utilde per equation
    ENDIF
#else
    nut = ntorloc*(Nfl*Nf + Np2d*N2d) ! Size of utilde per equation
#endif
    !                                                nut  = ntorloc*(Nfl*Nf + Np2D*N2D)  ! Size of utilde per equation
    Nfdir = Mesh%Ndir

    ! Indices
    indl = (/(i,i=1,Nfl)/)
    ind2 = (/(i,i=1,Np2D)/)
    ind3 = (/(i,i=1,Np)/)

    ALLOCATE (u(Ne*Np,neq))
    ALLOCATE (u_tilde(nut,neq))
    u_tilde = 0.d0
    u = 0.d0
    u = TRANSPOSE(RESHAPE(sol%u,(/neq,Ne*Np/)))

    ! Loop in elements
    c = 0
    DO itor = 1,ntorloc
       ! Poloidal faces
       DO iel = 1,N2D
          iElem = (itor - 1)*N2D+iel
          ind_ue = (iElem - 1)*Np + ind3
          u_tilde(c + ind2,:) = u(ind_ue(ind2),:)
          c = c + Np2D
       END DO

       ! Toroidal interior faces
       DO iFace = 1,Mesh%Nintfaces
          iel = Mesh%intfaces(iFace,1)
          ifa = Mesh%intfaces(iFace,2)
          iElem = (itor - 1)*N2D+iel
          ind_ue = (iElem - 1)*Np + ind3
          CALL copy_lateral_trace()
          c = c + Nfl
       END DO

       ! Toroidal exterior faces
       DO iFace = 1,Mesh%Nextfaces
          iel = Mesh%extfaces(iFace,1)
          ifa = Mesh%extfaces(iFace,2)
          IF (.NOT. Mesh%Fdir(iel,ifa)) THEN
             iElem = (itor - 1)*N2D+iel
             ind_ue = (iElem - 1)*Np + ind3
             CALL copy_lateral_trace()
             c = c + Nfl
          END IF
       END DO
    END DO

#ifdef PARALL
    ! Add solution on toroidal ghost faces
    IF (MPIvar%ntor .GT. 1) THEN
       sh = (Np1Dtor - 1)*Np2d
       DO iel = 1,N2D
          iElem = (ntorloc - 1)*N2D+iel
          ind_ue = (iElem - 1)*Np + ind3
          u_tilde(c + ind2,:) = u(ind_ue(ind2 + sh),:)
          c = c + Np2D
       END DO
    ENDIF
#endif
    sol%u_tilde = RESHAPE(TRANSPOSE(u_tilde),(/nut*neq/))

    DEALLOCATE (u,u_tilde)

  CONTAINS

    SUBROUTINE copy_lateral_trace()
#ifdef PARALL
      INTEGER :: plane, node, source_node

      ! MPI trace storage uses the global face order, including for ghost faces.
      IF (Mesh%flipFace(iel,ifa)) THEN
         DO plane = 0, Np1Dtor - 1
            DO node = 1, Np1Dpol
               source_node = plane*Np1Dpol + Np1Dpol + 1 - node
               u_tilde(c + plane*Np1Dpol + node,:) = u(ind_ue(refElTor%faceNodes3(ifa,source_node)),:)
            END DO
         END DO
      ELSE
#endif
         u_tilde(c + indl,:) = u(ind_ue(refElTor%faceNodes3(ifa,:)),:)
#ifdef PARALL
      END IF
#endif
    END SUBROUTINE copy_lateral_trace
  END SUBROUTINE extractFaceSolution
#else
  SUBROUTINE extractFaceSolution
    INTEGER :: neq,Ne,Nf,Nfe,unkF,Np,Nfp,iElem,ifa,iFace,i
    INTEGER :: ind_uf(1:Mesh%Nnodesperface),faceNodes(1:Mesh%Nnodesperface)
    INTEGER :: ind_ue(1:Mesh%Nnodesperelem)
    REAL*8,ALLOCATABLE :: u(:,:),u_tilde(:,:)

    sol%u_tilde = 0.d0
    neq = phys%Neq
    Ne = Mesh%Nelems
    Nf = Mesh%Nfaces
    Nfe = refElPol%Nfaces
    unkF = Mesh%ukf
    Np = Mesh%Nnodesperelem
    Nfp = Mesh%Nnodesperface

    ALLOCATE (u(1:Ne*Np,1:neq))
    ALLOCATE (u_tilde(1:Nf*Nfp,1:neq))
    u_tilde = 0.d0
    u = 0.d0
    u = TRANSPOSE(RESHAPE(sol%u,(/neq,Ne*Np/)))

    DO iFace = 1,Mesh%Nintfaces
       iElem = Mesh%intfaces(iFace,1)
       ifa = Mesh%intfaces(iFace,2)
       ind_ue = (iElem - 1)*Np + (/(i,i=1,Np)/)
       ind_uf = (iFace - 1)*Nfp + (/(i,i=1,Nfp)/)
       faceNodes = refElPol%Face_nodes(ifa,:)
       u_tilde(ind_uf,:) = u(ind_ue(faceNodes),:)
    END DO

    DO iFace = 1,Mesh%Nextfaces
       iElem = Mesh%extfaces(iFace,1)
       ifa = Mesh%extfaces(iFace,2)
       IF (.NOT. Mesh%Fdir(iElem,ifa)) THEN
          ind_ue = (iElem - 1)*Np + (/(i,i=1,Np)/)
          IF (Mesh%flipFace(iElem,ifa)) THEN
             ind_uf = Mesh%Nintfaces*Nfp + (iFace - 1)*Nfp + (/(i,i=Nfp,1,-1)/)
          ELSE
             ind_uf = Mesh%Nintfaces*Nfp + (iFace - 1)*Nfp + (/(i,i=1,Nfp)/)
          ENDIF
          faceNodes = refElPol%Face_nodes(ifa,:)
          u_tilde(ind_uf,:) = u(ind_ue(faceNodes),:)
       END IF
    END DO
    sol%u_tilde = RESHAPE(TRANSPOSE(u_tilde),(/Nf*Nfp*neq/))

    DEALLOCATE (u,u_tilde)
  END SUBROUTINE extractFaceSolution
#endif

  SUBROUTINE add_initial_perturbation()
    IF (switch%pertini .EQ. 1) THEN
       CALL add_perturbation()
       WRITE(6,*) "Adding perturbation to the initial solution"
    ELSE IF (switch%pertini .EQ. 2) THEN
       CALL add_blob()
       WRITE(6,*) "Adding density blob to initial solution"
    ENDIF
  ENDSUBROUTINE add_initial_perturbation

  SUBROUTINE add_perturbation()
    INTEGER             :: Np
    INTEGER             :: iel,i,imod,nmod,ieq,indl, iel2, iphi
    INTEGER,ALLOCATABLE :: ind(:)
    REAL*8              :: Xe(Mesh%Nnodesperelem,Mesh%Ndim),pertphi,perttheta
    REAL*8              :: phi,amp
    REAL*8,ALLOCATABLE  :: u(:,:)

#ifdef TOR3D
    INTEGER             :: itor, itorg, itheta, Np1d, Np2d, ntorloc
    REAL*8              :: tdiv(numer%ntor + 1), tel(refElTor%Nnodes1d)
    REAL*8              :: htor, theta
#endif

    ALLOCATE(u(SIZE(sol%u)/phys%neq,phys%neq))
    u = TRANSPOSE(RESHAPE(sol%u,[phys%neq,SIZE(sol%u)/phys%neq]))

    amp = 1e-3
    nmod = 10

#ifdef TOR3D
#ifdef PARALL
    IF (MPIvar%ntor .GT. 1) THEN
       ntorloc = numer%ntor/MPIvar%ntor + 1
    ELSE
       ntorloc = numer%ntor
    ENDIF
#else
    ntorloc = numer%ntor
#endif
    Np1d = refElTor%Nnodes1D             ! N. of nodes for each toroidal 1d element
    Np2d = refElPol%Nnodes2D             ! N. of nodes for each poloidal 2D element
    Np = Np2d*Np1d                     ! N. of nodes for each 3D element
#else
    Np = refElPol%Nnodes2D
#endif

    ALLOCATE(ind(Np))
    ind = 0

#ifdef TOR3D
    htor = numer%tmax/numer%ntor
    tdiv = 0.
    DO i = 1,numer%ntor
       tdiv(i + 1) = i*htor
    END DO

    DO itor = 1,ntorloc
#ifdef PARALL
       itorg = itor + (MPIvar%itor - 1)*numer%ntor/MPIvar%ntor
       IF (itorg == numer%ntor + 1) itorg = 1
#else
       itorg = itor
       tel = tdiv(itorg) + 0.5*(refElTor%coord1d+1)*(tdiv(itorg + 1) - tdiv(itorg))
#endif
#endif
       DO iel2 = 1,Mesh%Nelems
          iel = iel2
#ifdef TOR3D
          iel = (itor - 1)*Mesh%Nelems+iel2
#endif
          ind = (iel - 1)*Np + (/(i,i=1,Np)/)
          Xe = Mesh%X(Mesh%T(iel2,:),:)*simpar%refval_length
          perttheta = 1.

          DO imod=1,Nmod
#ifdef TOR3D
             DO itheta =1,refElTor%Nnodes1d
                theta = tel(itheta)
                perttheta = 1+amp*(COS(imod*theta))
#endif
                DO iphi = 1,refElPol%Nnodes2D
                   phi = ATAN2(Xe(iphi,2),Xe(iphi,1)-geom%R0)
                   pertphi = (1+amp*(COS(imod*phi)))
                   indl = iphi
#ifdef TOR3D
                   indl = (itheta-1)*refElPol%Nnodes2D+iphi
#endif
                   DO ieq = 1,phys%neq
                      u(ind(indl),ieq) = u(ind(indl),ieq)*pertphi*perttheta
                   END DO ! ieq
                END DO ! iphi
#ifdef TOR3D
             END DO ! itheta
#endif
          END DO ! modes
       END DO ! elements 2d
#ifdef TOR3D
    END DO ! toroidal loop
#endif
    sol%u = col(TRANSPOSE(u))
    DEALLOCATE(ind,u)

  END SUBROUTINE add_perturbation

  SUBROUTINE add_blob()
    INTEGER             :: iel,i
    INTEGER             :: ind(refElPol%Nnodes2D)
    REAL*8              :: Xe(refElPol%Nnodes2D,Mesh%Ndim)
    REAL*8              :: xmax,xmin,ymax,ymin,xm,ym,smod,rs,xsource,ysource
    REAL*8              :: dsource(refElPol%Nnodes2D),aux(refElPol%Nnodes2D)
    REAL*8,ALLOCATABLE  :: u(:,:)

#ifdef TOR3D
    WRITE(6,*) "Blob perturbation not implemented yet"
    STOP
#endif

    ALLOCATE(u(SIZE(sol%u)/phys%neq,phys%neq))
    u = TRANSPOSE(RESHAPE(sol%u,[phys%neq,SIZE(sol%u)/phys%neq]))

    xmax = Mesh%xmax
    xmin = Mesh%xmin
    ymax = Mesh%ymax
    ymin = Mesh%ymin
    xm = 0.5*(xmax+xmin)
    ym = 0.5*(ymax+ymin)

    DO iel = 1,Mesh%Nelems
       ind = (iel - 1)*refElPol%Nnodes2D + (/(i,i=1,refElPol%Nnodes2D)/)
       Xe = Mesh%X(Mesh%T(iel,:),:)
       smod = 0.2
       rs = 0.04/simpar%refval_length
       xsource = xm+0.85*(xmax-xm)
       ysource = ym
       dsource   = SQRT((Xe(:,1)-xsource)**2+(Xe(:,2)-ysource)**2)
       aux = -dsource**2/rs**2
       DO i=1,refElPol%Nnodes2D
          IF (aux(i).GT.-30) THEN
             u(ind(i),1) =  u(ind(i),1)+smod*EXP(aux(i))
          ENDIF
       END DO
    END DO ! elements 2d

    sol%u = col(TRANSPOSE(u))

    DEALLOCATE(u)
  END SUBROUTINE add_blob



#ifdef WITH_PETSC
  SUBROUTINE InitPETSC
#include "petsc/finclude/petsc.h"
    USE petsc, ONLY: PetscInitializeNoArguments, PetscInitialized
    !use petscsys
    USE MPI_OMP
    IMPLICIT NONE

    PetscErrorCode :: ierr
    PetscBool      :: initialized

    ! Init PETSC
    CALL PetscInitialized(initialized, ierr)
    IF (.NOT. initialized) THEN
       CALL petscinitializenoarguments(ierr) ! Default communicator = MPI_COMM_WORLD
    ENDIF

    IF (ierr .NE. 0) THEN
       PRINT*,'Unable to initialize PETSc even though it was requested. Aborting...'
       CALL MPI_Abort(MPI_COMM_WORLD,-1,ierr)
    ENDIF

  END SUBROUTINE InitPETSC

  SUBROUTINE FinalizePETSC
#include "petsc/finclude/petsc.h"
    USE petsc, ONLY: PetscFinalize, PetscFinalized
    USE MPI_OMP
    IMPLICIT NONE

    PetscErrorCode :: ierr
    PetscBool      :: finalized

    ! Init PETSC

    CALL PetscFinalized(finalized, ierr)
    IF (.NOT. finalized) THEN
       CALL PetscFinalize(ierr) ! Default communicator = MPI_COMM_WORLD
    ENDIF
    IF (ierr .NE. 0) THEN
       PRINT*,'Unable to finalize PETSc even though it was requested. Aborting...'
       CALL MPI_Abort(MPI_COMM_WORLD,-1,ierr)
    ENDIF

  END SUBROUTINE FinalizePETSC
#endif
END MODULE initialization

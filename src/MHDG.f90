PROGRAM MHDG
   USE Main_utils

   IMPLICIT NONE

   INTEGER*8                      :: file_id, group_id1
   CHARACTER(LEN=255)             :: h5_filename
   ! Initialize MPI
   CALL init_MPI_OMP()

   ! check initial arguments like mesh, initial solution etc
   CALL check_input_arguments()

   ! Start timing the code
   CALL cpu_TIME(time_start)
   CALL system_CLOCK(clock_start, clock_rate)

   IF (MPIvar%glob_id .EQ. 0) THEN
      WRITE (6, *) "STARTING"
   END IF

   ! Number of threads
   Nthreads = OMPvar%Nthreads

   IF (MPIvar%glob_id .EQ. 0) THEN
      WRITE (6, *) "Using ", Nthreads, " threads"
   END IF

   ! Read input file param.txt
   CALL read_input()

#ifdef WITH_PETSC
   IF (lssolver%sollib .EQ. 3) THEN
      CALL InitPETSC()
   END IF
#endif

   ! Set parallelization division in toroidal and poloidal plane
#ifdef TOR3D
#ifdef PARALL
   CALL set_divisions()
#endif
#endif

   ! Initialization of the simulation parameters !TODO check if I need to pass dt to init_sim
   CALL init_sim(nts, dt)

   ! Load the mesh
   CALL load_mesh()

   ! Linear solver: set the start to true
   matK%start = .TRUE.
   IF (lssolver%timing) THEN
      CALL init_solve_timing()
   END IF

   ! Initialize marked elements for thresholds
   ALLOCATE (mkelms(Mesh%Nelems))
   mkelms = .FALSE.

   ! Create the reference element based on the mesh type
   CALL create_reference_element(refElPol, 2, verbose=1)

   ! Check if the parameters are consistent and stop the code if not
   CALL error_checking()

   IF(reorder) THEN
      CALL reorder_mesh(perm_elems)
      CALL free_mesh_ordered()
   END IF

   ! Mesh preprocess: create the mesh related structures
   ! used in the HDG scheme
   ierr = 1
#ifdef PARALL
   CALL mesh_preprocess_serial(ierr)
#else
   CALL mesh_preprocess(ierr)
#endif

   ! if(MPIVar%glob_size .eq. 1) then
   !    ! Create file
   !    call HDF5_create('intfaces.h5', file_id, ierr)
   !    ! save Mesh_in related arrays
   !    call HDF5_group_create('faces', file_id, group_id1, ierr)
   !    call HDF5_array2D_saving_int(group_id1, mesh%intfaces, SIZE(mesh%intfaces, 1),SIZE(mesh%intfaces, 2), 'intfaces')
   !    call HDF5_array2D_saving_int(group_id1, mesh%extfaces, SIZE(mesh%extfaces, 1),SIZE(mesh%extfaces, 2), 'extfaces')
   !    call HDF5_array1D_saving_int(group_id1, perm_elems, SIZE(perm_elems), 'perm_elems')
   !    call HDF5_group_close(group_id1, ierr)
   !    call HDF5_close(file_id)
   ! end if



#ifdef TOR3D
! create toroidal reference element and toroidal structures
   CALL create_reference_element(refElTor, 1, numer%ptor, verbose=1)
   CALL create_toroidal_structures(refElTor, refElPol)
   ! Define toroidal discretization
   CALL define_toroidal_discretization()
#endif

   ! initialise magnetic field (the mesh is needed)
   CALL initialize_magnetic_field_Jtor()
   ! load magnetic field and Jtor
   CALL load_magnetic_field_Jtor()

   IF (switch%gmsh2h5) THEN
      h5_filename = TRIM(ADJUSTL(mesh_name))
      CALL HDF5_save_mesh_serial(Mesh, h5_filename)
   END IF

   ! initialise solution
   CALL initialize_solution()

   IF(reorder) THEN
      CALL reorder_solution(perm_elems)
      DEALLOCATE(perm_elems)
   END IF

#ifdef PARALL
   ! just decompose the domain
   CALL domain_decomposition(mesh_name)
   ! decompose the solution over the processes
   CALL solution_decomposition()
   ! decompose the magnetic field and Jtor over the processes
   CALL Bfield_Jtor_decomposition()
#ifdef TOR3D
   ! REcreate toroidal reference element and toroidal structures
   !call create_reference_element(refElTor, 1, numer%ptor, verbose = 1)
   !call create_toroidal_structures(refElTor, refElPol)
   ! Define toroidal discretization
   CALL define_toroidal_discretization()
#endif
#endif
   restart_adapt = adapt%rest_adapt
   CALL set_parameters()

#ifdef PARALL
   ! initialise comunication
   CALL init_com()
#endif

   ! Allocation and initialization of the elemental matrices
   CALL init_elmat()

   ! Compute first equation (definition of the gradient)
   CALL HDG_precalculatedfirstequation()

   ! Initialize shock capturing
   CALL initializeShockCapturing()

   ! add initial perturbation (pertini), magnetic or blob
   CALL add_initial_perturbation()

   ! Initialise puff, only if neutrals are present
   CALL initialize_puff()

   ! save solution
   CALL setSolName(save_name, mesh_name, 0, .TRUE., .FALSE.)
   CALL HDF5_save_solution(save_name)

   CALL mpi_barrier(MPI_COMM_WORLD, ierr)

   ! allocate and initialize uiter, uiter_best, qiter_best, u0, u_conv, q_conv
   CALL initialize_solu0_uiter_uconv()

   errNR_adapt = 1e10
   ir_adapt = 0
   ir_check = 0

   it0 = 1
   IF (switch%ME .AND. time%it .NE. 0) it0 = time%it
   IF (switch%ME) THEN
      time%dt = time%dt_ME/simpar%refval_time
   END IF
   dt0 = time%dt

   !*******************************************************
   !                  TIME LOOP
   !*******************************************************
   DO it = it0, nts ! ************ TIME LOOP *********************

      ! if a new time step starts, it means that the solution converged sol%u_conv = sol%u, sol%q_conv = sol%q
      CALL update_uconv_qconv(sol%u, sol%q)

      ! Actualization of time
      time%t = time%t + time%dt
      time%it = time%it + 1
      time%ik = time%ik + 1
      sol%Nt = sol%Nt + 1

      IF (MPIvar%glob_id .EQ. 0) THEN
         WRITE (6, '(" *", 60("*"), "**")')
         WRITE (6, '(" *", 20X,    "Time iteration   = ", I5, 16X, " *")') time%it
         WRITE (6, '(" *", 60("*"), "**")')
      END IF

      !*******************************************************
      !             Newton-Raphson iterations
      !*******************************************************
      ! uiter = sol%u0
      CALL update_uiter()

      time_adapt = adapt%time_adapt

      IF(phys%diff_n/0.038 .LT. 3) THEN
         switch%diffred = 0.85
      END IF



      ir = 1
      DO WHILE (ir .LE. numer%nrp) ! ************ NEWTON-RAPHSON LOOP *********************

         ir_count_adapt = ir_count_adapt + 1

         CALL update_dumpnr()

         IF (MPIvar%glob_id .EQ. 0) THEN
            WRITE (6, *) "***** NR iteration: ", ir, "*****"
            WRITE (6, *) "NR dumping factor:  ", numer%dumpnr
         END IF

         ! Compute Jacobian
         CALL HDG_computeJacobian()

         ! Set boundary conditions
         CALL hdg_BC()

         ! Compute elemental mapping
         CALL hdg_Mapping()

         ! Assembly the global matrix
         CALL hdg_Assembly()

         ! if(MPIVar%glob_size .eq. 1) then
         !    ! Create file
         !    call HDF5_create('matK.h5', file_id, ierr)
         !    ! save Mesh_in related arrays
         !    call HDF5_group_create('mat', file_id, group_id1, ierr)
         !    call HDF5_integer_saving(group_id1, matk%n, 'n')
         !    call HDF5_integer_saving(group_id1, matk%nnz, 'nnz')
         !    call HDF5_array1D_saving_int(group_id1, matk%rowptr, SIZE(matk%rowptr), 'rowptr')
         !    call HDF5_array1D_saving_int(group_id1, matk%cols, SIZE(matk%cols), 'cols')
         !    call HDF5_array1D_saving(group_id1, matk%vals, SIZE(matk%vals), 'vals')
         !    call HDF5_array1D_saving_int(group_id1, matk%loc2glob, SIZE(matk%loc2glob), 'loc2glob')
         !    call HDF5_array1D_saving(group_id1, rhs%vals, SIZE(rhs%vals), 'rhs_vals')
         !    call HDF5_array1D_saving_int(group_id1, rhs%loc2glob, SIZE(rhs%loc2glob), 'rhs_loc2glob')
         !    call HDF5_group_close(group_id1, ierr)
         !    call HDF5_close(file_id)
         ! end if

         ! Solve linear system
#ifdef WITH_PETSC
         CALL solve_global_system(ir)
#else
         CALL solve_global_system()
#endif

         ! Compute element-by-element solution
         CALL compute_element_solution()
         ! Check for NaN (should work with optimization flags)
         CALL check_for_NaNs()

         IF ((adapt%adaptivity .AND. restart_adapt) .OR. (time_adapt .AND. (MOD(it, adapt%freq_t_adapt) .EQ. 0))) THEN

            IF (switch%ME .EQV. .TRUE.) THEN
               time%it = time%it - 1
            END IF

            CALL adaptivity()

            CALL update_u0(sol%u)
            CALL free_mesh_loc(Mesh_prec)
            CALL deep_copy_mesh_struct(Mesh, Mesh_prec)

            IF (switch%ME .EQV. .TRUE.) THEN
               time%it = time%it + 1
            END IF

            DEALLOCATE (uiter)
            ALLOCATE (uiter(SIZE(sol%u)))
            uiter = 0.
         END IF

         ! Apply threshold
         ! call HDG_applyThreshold(mkelms)

         ! Apply filtering
         ! call HDG_FilterSolution()

         ! save solution
         IF (switch%saveNR) THEN
            CALL setSolName(save_name, mesh_name, ir, .FALSE., .TRUE.)
            CALL HDF5_save_solution(save_name)
         END IF

         ! Compute error on oscillations, print max value of oscillation and save solution as check-point if oscillations are lower than threshold
         IF (adapt%adaptivity) THEN
            CALL compute_error_oscillations(oscillations, min_osc, max_osc, n_osc, ir, ir_check, Mesh_prec)
         END IF



         ! Check convergence of Newton-Raphson
         errNR = computeResidual(sol%u, uiter, 1.)
         errNR = errNR/numer%dumpnr

         IF (MPIvar%glob_id .EQ. 0) THEN
            WRITE (*, *) "Error:                  ", errNR
#ifdef WITH_PETSC
            IF (lssolver%sollib .EQ. 3) THEN
               WRITE (*, *) "Relative Residue PETSc: ", matPETSC%residue
               WRITE (*, *) "Number of Iterations:   ", matPETSC%its
               WRITE (*, *) "Converged Reason:       ", matPETSC%convergedReason
            END IF
#endif
         END IF

         IF (errNR .LT. numer%tNR) THEN
            ! save check-point solution if NR error is smaller than threshold
            IF (MPIvar%glob_id .EQ. 0) THEN
               WRITE (*, *) "Solution saved as checkpoint."
            END IF

            CALL update_uconv_qconv(uiter_best, qiter_best)
            errNR_adapt = 1e10
            ir_adapt = 0
            ir_check = 1
            CALL free_mesh_loc(Mesh_prec)
            CALL deep_copy_mesh_struct(Mesh, Mesh_prec)
            EXIT
         ELSEIF (errNR .GT. numer%div) THEN
            WRITE (6, *) 'Problem in the N-R procedure'
            STOP
         ELSE
            uiter = sol%u
            !! ADAPTIVITY
            IF (errNR .LT. errNR_adapt) THEN

               errNR_adapt = errNR
               ir_adapt = ir

               ! if the NR is the lowest reached so far, then save it as best check-point
               IF (MPIvar%glob_id .EQ. 0) THEN
                  WRITE (*, *) "Solution saved as last checkpoint."
               END IF

               CALL update_uiter_qiter_best(uiter_best, qiter_best, sol%u, sol%q)
               divergence_counter_adapt = 0
            ELSEIF (errNR .GT. errNR_adapt) THEN
               divergence_counter_adapt = divergence_counter_adapt + 1
            END IF

            IF (MPIvar%glob_id .EQ. 0) THEN
               WRITE (*, *) "ir_check: ", ir_check
            END IF

            ! call adaptivity if one of the following conditions is respected
            !if ((adapt%adaptivity) .and. ((adapt%osc_adapt .and. (max_osc .gt. adapt%osc_tol)) .or. ((adapt%NR_adapt) .and. (MOD(ir,adapt%freq_NR_adapt) .eq. 0))  .or. (ir_count_adapt .eq. 10))) then !  .or. (flag)) then
            IF ((adapt%adaptivity) .AND. ((adapt%osc_adapt .AND. (max_osc .GT. adapt%osc_tol)) .OR. ((adapt%NR_adapt) .AND. (MOD(ir,adapt%freq_NR_adapt) .EQ. 0)))) THEN !  .or. (flag)) then
               IF (switch%ME .EQV. .TRUE.) THEN
                  time%it = time%it - 1
               END IF

               ! call adaptivity precedure
               CALL adaptivity()

               IF (switch%ME .EQV. .TRUE.) THEN
                  time%it = time%it + 1
               END IF

               ! u0 also needs to be projected from old mesh to new mesh
               CALL project_u0_newmesh()

               IF ((adapt%NR_adapt) .AND. (MOD(ir, adapt%freq_NR_adapt) .EQ. 0)) THEN
                  ! Update check-point solution to the one projected on the new mesh
                  DEALLOCATE (sol%u_conv)
                  ALLOCATE (sol%u_conv(SIZE(sol%u)))
                  sol%u_conv = sol%u
                  DEALLOCATE (sol%q_conv)
                  ALLOCATE (sol%q_conv(SIZE(sol%q)))
                  sol%q_conv = sol%q
               END IF

               ! update uiter to new mapped solution
               CALL update_uiter()

               IF (ir_check .NE. numer%nrp) THEN
                  ir = ir_check
               ELSE
                  ir = 0
               END IF

               CALL free_mesh_loc(Mesh_prec)
               CALL deep_copy_mesh_struct(Mesh, Mesh_prec)

            END IF
         END IF

         IF (MPIvar%glob_id .EQ. 0) THEN
            WRITE (6, *) "*********************************"
            WRITE (6, *) " "
            WRITE (6, *) " "
         END IF
         ir = ir + 1
      END DO ! ************ end OF NEWTON-RAPHSON LOOP *********************

      !  ! Apply threshold
      !  call HDG_applyThreshold()

      ! Check convergence in time advancing and update
      errlstime = computeResidual(sol%u, sol%u0(:, 1), time%dt)
      sol%tres(sol%Nt) = errlstime
      sol%time(sol%Nt) = time%t

      ! Display results
      IF (MOD(time%it, utils%freqdisp) .EQ. 0) THEN
         CALL displayResults()
      END IF

      ! Check for NaN (doesn't work with optimization flags)
      CALL check_for_NaNs()

      IF (.NOT. switch%steady) THEN
         ! save solution
         IF (MOD(time%it, utils%freqsave) .EQ. 0) THEN
            CALL setSolName(save_name, mesh_name, time%it, .TRUE., .FALSE.)
            CALL HDF5_save_solution(save_name)
         END IF

         !****************************************
         ! Check steady state and update or exit
         !****************************************
         IF (errlstime .LT. numer%tTM) THEN
            IF ((switch%psdtime) .AND. (it .NE. nts)) THEN
               ! Pseudo-time simulation

               ! save solution
               CALL setSolName(save_name, mesh_name, it, .TRUE., .TRUE.)
               CALL HDF5_save_solution(save_name)

               ! reduce diffusion
               CALL reduce_diffusion()

               ! update sol%u0
               CALL update_solution()
               time%it = 0

            ELSE
               ! Time advancing simulation
               IF (MPIvar%glob_id .EQ. 0) THEN
                  WRITE (6, *) "**********************"
                  WRITE (6, *) "Time scheme converged!"
                  WRITE (6, *) "**********************"
               END IF
               EXIT ! Here I exit the time advancing scheme if I reach convergence
            END IF
         ELSEIF (errlstime .GT. numer%div) THEN
            WRITE (6, *) 'Problem in the time advancing scheme'
            STOP
         ELSE

            ! update u0
            CALL update_solution()

            ! if moving equilibrium case then update the magnetic field, otherwise just continue
            IF (switch%ME) THEN
               ! ReLoad magnetic field and Jtor
               CALL load_magnetic_field()
               CALL loadJtorMap()
               CALL SetPuff()
               time%dt = time%dt_ME/simpar%refval_time
            END IF
         END IF
      ELSE
         IF (switch%psdtime .AND. it .NE. nts) THEN
            ! save solution
            CALL setSolName(save_name, mesh_name, it, .TRUE., .TRUE.)
            CALL HDF5_save_solution(save_name)

            CALL reduce_diffusion()

            CALL update_solution()
            time%it = 0
         ELSE
            EXIT
         END IF
      END IF

      IF (checkpoint .GT. 1) THEN
         convergence_counter = convergence_counter + 1
      END IF

   END DO ! ************ end OF THE TIME LOOP *********************

   ! save solution
   CALL setSolName(save_name, mesh_name, time%it, .TRUE., .TRUE.)
   CALL HDF5_save_solution(save_name)

   CALL cpu_TIME(time_end)
   CALL system_CLOCK(clock_end, clock_rate)
   PRINT '("Elapsed cpu-time = ",f10.3," seconds.")', time_end - time_start
   PRINT '("Elapsed run-time = ",f10.3," seconds.")', (clock_end - clock_start)/REAL(clock_rate)

   ! Print timing infos
   CALL print_timing_infos()

   IF (switch%testcase < 5) THEN
      ALLOCATE (L2err(phys%neq))
      CALL computeL2ErrorAnalyticSol(L2err)
      WRITE (6, *) " "
      DO i = 1, phys%Neq
         WRITE (6, '(A,I1,A,ES16.5)') "L2 error in U(", i, ") = ", L2err(i)
      END DO
      DEALLOCATE (L2err)
   END IF

   ! free all main allocatables and global variables
   CALL free_main()

END PROGRAM MHDG

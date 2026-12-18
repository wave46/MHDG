#---------------------------------------
# project: MHDG
# Makefile
# date: 12/02/2016
#---------------------------------------
include Make.inc/arch.make

HEAT_FLUX_OBJECTS = heat_fluxes.o heat_flux_classical.o heat_flux_core_corrections.o heat_flux_free_streaming.o
HEAT_CONDUCTION_OBJECTS = $(HEAT_FLUX_OBJECTS) flux_surface_geometry.o magnetic_topology.o interpolation.o
TRANSPORT_1D_DIR = $(SDIR)/Models/NGammaTiTe/transport_1d
PHYSICS_CHECK_OBJECTS = neutral_wall_physics_check.o globals.o neutral_flux_limiter.o $(HEAT_CONDUCTION_OBJECTS)

BALANCE_DIAGNOSTICS_OBJECTS = balance_diagnostics.o \
	balance_diagnostics_common.o balance_diagnostics_accumulation.o \
	balance_diagnostics_bc.o \
	balance_diagnostics_reporting.o balance_diagnostics_output.o

.PHONY : MHDG clean check-magnetic-topology check-magnetic-geometry check-transport-region-policy check-transport-taper check-transport-pinch check-transport-relaxation check-neutral-flux-limiter check-neutral-wall-flux check-neutral-wall-input check-neutral-wall-diagnostics check-me-restart
.PHONY : check-transport-band check-transport-prescribed
.PHONY : check-adaptivity-estimator check-adaptive-transfer-limiter
.PHONY : check-adaptive-checkpoint
.PHONY : check-field-repair
.PHONY : check-adaptive-element-limit
.PHONY : check-projection-recovery
.PHONY : check-divergence-refinement
.PHONY : check-equilibrium-series check-moving-3d-field
.PHONY : check-linear-solve-status
.PHONY : check-petsc-coo check-petsc-multigrid
.PHONY : check-newton-damping
.PHONY : check-bdf-coefficients
.PHONY : check-toroidal-gradient check-toroidal-trace
.PHONY : check-strong-dirichlet
.PHONY : check-amjuel-extrapolation
.PHONY : check-neutral-energy-source
.PHONY : check-neutral-source
.PHONY : check-neutral-gamma-transport
.PHONY : check-heat-flux-limiter
.PHONY : check-energy-conductivity
.PHONY : check-temperature-exchange
.PHONY : check-stabilization
.PHONY : check-exchange-domain
.PHONY : check-ohmic-source
.PHONY : check-initial-profile
.PHONY : check-smooth-transition
.PHONY : check-linear-algebra
.PHONY : check-triangle-fekete-nodes
.PHONY : check-density-chord

all : allseq

allseq : MHDG

#allpar : checkmodepar plato geninitsol
#	@echo 'Makefile done'

default : MHDG

MHDG : MHDG-$(MDL)-$(MODE)-$(DIM)

Convergence : Convergence-$(MDL)-$(DIM)
	@echo ' '
	@echo '===================================================='
	@echo ' Executable done : $<'
	@echo '===================================================='
	@echo ' '


clean:
	@echo "Cleaning *.o *.mod *.F"
	$(RM) *.o *.mod *.smod *.kmo  *.F *.f90 *.F90
	$(RM) $(METIS_CONFIG_FILE) $(METIS_CONFIG_FILE).tmp
	$(RM) MHDG-* Convergence *~
	$(RM) magnetic_topology_check magnetic_geometry_check density_chord_check
	$(RM) transport_region_policy_check transport_taper_check transport_pinch_check transport_relaxation_check
	$(RM) transport_band_check transport_prescribed_check
	$(RM) neutral_flux_limiter_check neutral_wall_flux_check neutral_wall_input_check neutral_wall_diagnostics_check
	$(RM) me_restart_check gaussian_sources_check
	$(RM) adaptivity_estimator_check adaptive_transfer_limiter_check
	$(RM) adaptive_checkpoint_check
	$(RM) field_repair_check adaptive_element_limit_check projection_recovery_check
	$(RM) divergence_refinement_check
	$(RM) bdf_coefficients_check linear_solve_status_check
	$(RM) petsc_coo_check
	$(RM) newton_damping_check hdg_residual_check
	$(RM) toroidal_gradient_check toroidal_trace_check
	$(RM) strong_dirichlet_check
	$(RM) amjuel_extrapolation_check
	$(RM) neutral_energy_source_check
	$(RM) neutral_source_check
	$(RM) neutral_gamma_transport_check
	$(RM) heat_flux_limiter_check stabilization_values_check
	$(RM) energy_conductivity_check neoclassical_heat_check
	$(RM) temperature_exchange_check physical_gradients_check
	$(RM) exchange_domain_check
	$(RM) ohmic_source_check
	$(RM) initial_profile_check
	$(RM) linear_algebra_check smooth_transition_check
	$(RM) triangle_fekete_nodes_check

check-smooth-transition : smooth_transition.o
	$(FC) $(FCFLAGS) $(INC) -I. -O0 -fno-fast-math -fcheck=all -ffpe-trap=invalid,zero,overflow ../unit_tests/fortran/test_smooth_transition.f90 smooth_transition.o -o smooth_transition_check
	./smooth_transition_check

# Exercise the internal production routine without building an HDG mesh.
check-linear-algebra : LinearAlgebra.o
	$(FC) $(FCFLAGS) $(INC) -I. -O0 -fno-fast-math -fcheck=all -ffpe-trap=invalid,zero,overflow ../unit_tests/fortran/test_linear_algebra.f90 LinearAlgebra.o -o linear_algebra_check $(shell $(MHDG_PKG_CONFIG) --libs $(MHDG_BLAS_PACKAGES))
	OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 ./linear_algebra_check

check-triangle-fekete-nodes : reference_element.o globals.o types.o prec_const.o MPI_OMP.o LinearAlgebra.o PrintUtils.o HDF5_io.o
	$(FC) $(FCFLAGS) $(INC) -I. -O0 -fno-fast-math -fcheck=all ../unit_tests/fortran/test_triangle_fekete_nodes.f90 $^ -o triangle_fekete_nodes_check $(LIB)
	@set -e; dir=$$(mktemp -d); trap 'rm -f "$$dir/expected.h5"; rmdir "$$dir"' EXIT; \
	python3 ../tools/export_fekete_nodes.py "$$dir/expected.h5"; \
	cd "$$dir"; "$(CURDIR)/triangle_fekete_nodes_check" expected.h5

ifeq ($(PETSC),$(LIB_YES))
PETSC_CHECK_OBJECTS = solve_petsc.o globals.o MPI_OMP.o prec_const.o types.o mod_splines.o matrices_types.o reference_element.o LinearAlgebra.o PrintUtils.o HDF5_io.o

check-petsc-coo : $(PETSC_CHECK_OBJECTS)
	$(FC) $(FCFLAGS) $(INC) -I. -O0 -fcheck=all ../unit_tests/fortran/test_petsc_coo.f90 $^ -o petsc_coo_check $(LIB)
	OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 ./petsc_coo_check
else
check-petsc-coo :
	@echo '$@ requires PETSC=yes' >&2
	@exit 1
endif

ifeq ($(PETSC),$(LIB_YES))
ifeq ($(DIM),3D)
PETSC_MULTIGRID_TEST = ../unit_tests/fortran/test_petsc_multigrid_3d.f90
else
PETSC_MULTIGRID_TEST = ../unit_tests/fortran/test_petsc_multigrid.f90
endif

check-petsc-multigrid : $(PETSC_MULTIGRID_TEST) $(PETSC_CHECK_OBJECTS)
	$(FC) $(FCFLAGS) $(INC) -I. -O0 -fno-fast-math -fcheck=all $^ -o petsc_multigrid_check $(LIB)
	OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 ./petsc_multigrid_check
else
check-petsc-multigrid :
	@echo '$@ requires PETSC=yes' >&2
	@exit 1
endif

bdf_coefficients_routine.F : $(SDIR)/HDG/hdg_ComputeJacobian.f90
	sed -n '/^  SUBROUTINE setTimeIntegrationCoefficients(/,/^  ENDSUBROUTINE setTimeIntegrationCoefficients/p' $< > $@

check-bdf-coefficients : MHDG bdf_coefficients_routine.F
	$(FC) $(FCFLAGS) $(INC) -I. -O0 -fno-fast-math -fcheck=all ../unit_tests/fortran/test_bdf_coefficients.f90 time_stepping.o newton_predictor.o $(filter-out MHDG.o Convergence.o %_check.o time_stepping.o newton_predictor.o,$(wildcard *.o)) -o bdf_coefficients_check $(LIB)
	@output=$$(./bdf_coefficients_check); status=$$?; \
	printf '%s\n' "$$output"; \
	test "$$status" -eq 0 || exit "$$status"; \
	printf '%s\n' "$$output" | grep -Fxq 'BDF1-6 coefficients, fresh/restart history and reseeding: PASS' || { \
	  printf '%s\n' 'BDF check exited without reaching its completion marker' >&2; exit 1; \
	}

ifeq ($(DIM),$(DIM_3D))
check-toroidal-gradient : compute_element_solution.o MPI_OMP.o globals.o types.o mod_splines.o matrices_types.o prec_const.o
	$(FC) $(FCFLAGS) $(INC) -I. -O0 -fcheck=all ../unit_tests/fortran/test_toroidal_gradient.f90 $^ -o toroidal_gradient_check
	OMP_NUM_THREADS=1 ./toroidal_gradient_check
	OMP_NUM_THREADS=2 ./toroidal_gradient_check

check-toroidal-trace : hdg_Assembly.o LinearAlgebra.o MPI_OMP.o globals.o types.o mod_splines.o matrices_types.o prec_const.o
	$(FC) $(FCFLAGS) $(INC) -I. -O0 -fcheck=all ../unit_tests/fortran/test_toroidal_trace_assembly.f90 $^ -o toroidal_trace_check $(shell $(MHDG_PKG_CONFIG) --libs $(MHDG_BLAS_PACKAGES))
	OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 ./toroidal_trace_check
else
check-toroidal-gradient check-toroidal-trace :
	@echo '$@ requires DIM=3D' >&2
	@exit 1
endif

check-strong-dirichlet : MHDG
	python3 ../unit_tests/extract_strong_dirichlet.py $(SDIR)/HDG/hdg_ComputeJacobian.f90 $(SDIR)/HDG/hdg_BC.f90
	$(FC) $(FCFLAGS) $(INC) -I. -O0 -fno-fast-math -fcheck=all ../unit_tests/fortran/test_strong_dirichlet.f90 time_stepping.o newton_predictor.o $(filter-out MHDG.o Convergence.o %_check.o time_stepping.o newton_predictor.o,$(wildcard *.o)) -o strong_dirichlet_check $(LIB)
	OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 ./strong_dirichlet_check

.PHONY : check-neoclassical-heat
check-neoclassical-heat : $(PHYSICS_CHECK_OBJECTS)
	$(FC) $(FCFLAGS) $(INC) -I. -O0 -fno-fast-math -fcheck=all -ffpe-trap=invalid,zero,overflow ../unit_tests/fortran/test_neoclassical_heat.f90 $^ -Wl,--gc-sections -o neoclassical_heat_check
	./neoclassical_heat_check

# Compile these test drivers without fast math so their IEEE checks detect NaN.
check-magnetic-topology : interpolation.o magnetic_topology.o
	$(FC) $(FCFLAGS) $(INC) -I. -fno-fast-math ../unit_tests/fortran/test_magnetic_topology.f90 interpolation.o magnetic_topology.o -o magnetic_topology_check
	./magnetic_topology_check

check-magnetic-geometry : interpolation.o magnetic_topology.o magnetic_geometry_state.o
	$(FC) $(FCFLAGS) $(INC) -I. -fno-fast-math ../unit_tests/fortran/test_magnetic_geometry_state.f90 interpolation.o magnetic_topology.o magnetic_geometry_state.o -o magnetic_geometry_check
	./magnetic_geometry_check

check-transport-region-policy : interpolation.o magnetic_topology.o transport_models_1d_config.o
	$(FC) $(FCFLAGS) $(INC) -I. -fno-fast-math ../unit_tests/fortran/test_transport_region_policy.f90 interpolation.o magnetic_topology.o transport_models_1d_config.o -o transport_region_policy_check
	./transport_region_policy_check

check-transport-taper : interpolation.o magnetic_topology.o transport_models_1d_config.o
	$(FC) $(FCFLAGS) $(INC) -I. -fno-fast-math ../unit_tests/fortran/test_transport_taper.f90 interpolation.o magnetic_topology.o transport_models_1d_config.o -o transport_taper_check
	./transport_taper_check

check-transport-pinch : MHDG
	$(FC) $(FCFLAGS) $(INC) -I. -O0 -fno-fast-math -fcheck=all ../unit_tests/fortran/test_transport_pinch.f90 time_stepping.o newton_predictor.o $(filter-out MHDG.o Convergence.o %_check.o time_stepping.o newton_predictor.o,$(wildcard *.o)) -o transport_pinch_check $(LIB)
	python3 ../unit_tests/check_transport_pinch.py ./transport_pinch_check

check-transport-relaxation : MHDG
	$(FC) $(FCFLAGS) $(INC) -I. -O0 -fno-fast-math -fcheck=all ../unit_tests/fortran/test_transport_relaxation.f90 time_stepping.o newton_predictor.o $(filter-out MHDG.o Convergence.o %_check.o time_stepping.o newton_predictor.o,$(wildcard *.o)) -o transport_relaxation_check $(LIB)
	python3 ../unit_tests/check_transport_relaxation.py ./transport_relaxation_check

check-transport-band : MHDG
	$(FC) $(FCFLAGS) $(INC) -I. -O0 -fno-fast-math -fcheck=all ../unit_tests/fortran/test_transport_band.f90 time_stepping.o newton_predictor.o $(filter-out MHDG.o Convergence.o %_check.o time_stepping.o newton_predictor.o,$(wildcard *.o)) -o transport_band_check $(LIB)
	python3 ../unit_tests/check_transport_band.py ./transport_band_check

check-transport-prescribed : MHDG
	$(FC) $(FCFLAGS) $(INC) -I. -O0 -fno-fast-math -fcheck=all ../unit_tests/fortran/test_transport_prescribed.f90 time_stepping.o newton_predictor.o $(filter-out MHDG.o Convergence.o %_check.o time_stepping.o newton_predictor.o,$(wildcard *.o)) -o transport_prescribed_check $(LIB)
	python3 ../unit_tests/check_transport_prescribed.py ./transport_prescribed_check

check-neutral-flux-limiter : neutral_flux_limiter.o
	$(FC) $(FCFLAGS) $(INC) -I. ../unit_tests/fortran/test_neutral_flux_limiter.f90 neutral_flux_limiter.o -o neutral_flux_limiter_check
	./neutral_flux_limiter_check

neutral_wall_physics_check.o : physics.o
	$(FC) -c $(FCFLAGS) $(INC) -O0 -fno-fast-math -fcheck=all -ffunction-sections -fdata-sections physics.F -o $@

.PHONY : check-physical-gradients
check-physical-gradients : neutral_wall_physics_check.o globals.o
	$(FC) $(FCFLAGS) $(INC) -I. -O0 -fno-fast-math -fcheck=all ../unit_tests/fortran/test_physical_gradients.f90 $^ -Wl,--gc-sections -o physical_gradients_check
	./physical_gradients_check

check-neutral-wall-flux : $(PHYSICS_CHECK_OBJECTS)
	$(FC) $(FCFLAGS) $(INC) -I. -O0 -fno-fast-math -fcheck=all -ffpe-trap=invalid,zero,overflow ../unit_tests/fortran/test_neutral_wall_flux.f90 $(PHYSICS_CHECK_OBJECTS) -Wl,--gc-sections -o neutral_wall_flux_check
	./neutral_wall_flux_check

check-amjuel-extrapolation : $(PHYSICS_CHECK_OBJECTS)
	$(FC) $(FCFLAGS) $(INC) -I. -O0 -fno-fast-math -fcheck=all -ffpe-trap=invalid,zero,overflow ../unit_tests/fortran/test_amjuel_extrapolation.f90 $(PHYSICS_CHECK_OBJECTS) -Wl,--gc-sections -o amjuel_extrapolation_check
	./amjuel_extrapolation_check

check-energy-conductivity : $(PHYSICS_CHECK_OBJECTS)
	$(FC) $(FCFLAGS) $(INC) -I. -O0 -fno-fast-math -fcheck=all -ffpe-trap=invalid,zero,overflow ../unit_tests/fortran/test_energy_conductivity.f90 $(PHYSICS_CHECK_OBJECTS) -Wl,--gc-sections -o energy_conductivity_check
	./energy_conductivity_check

check-heat-flux-limiter : $(PHYSICS_CHECK_OBJECTS)
	$(FC) $(FCFLAGS) $(INC) -I. -O0 -fno-fast-math -fcheck=all -ffpe-trap=invalid,zero,overflow ../unit_tests/fortran/test_heat_flux_limiter.f90 $(PHYSICS_CHECK_OBJECTS) -Wl,--gc-sections -o heat_flux_limiter_check
	./heat_flux_limiter_check

.PHONY : check-heat-flux-assembly
check-heat-flux-assembly : physics.o globals.o
	python3 ../unit_tests/check_heat_flux_assembly.py --build-dir .

.PHONY : check-stabilization-values
check-stabilization-values : physics.o physics_stabilization.o globals.o neutral_flux_limiter.o
	python3 ../unit_tests/check_stabilization_values.py --build-dir .

# Full collision-temperature value/tangent, trial continuation and affine RHS.
check-temperature-exchange : $(PHYSICS_CHECK_OBJECTS) solver_status.o MPI_OMP.o
	$(FC) $(FCFLAGS) $(INC) -I. -O0 -fno-fast-math -fcheck=all -ffpe-trap=invalid,zero,overflow ../unit_tests/fortran/test_temperature_exchange.f90 $(PHYSICS_CHECK_OBJECTS) solver_status.o MPI_OMP.o -Wl,--gc-sections -o temperature_exchange_check
	./temperature_exchange_check

exchange_domain_check : MHDG
	$(FC) $(FCFLAGS) $(INC) -I. -O0 -fno-fast-math -fcheck=all ../unit_tests/fortran/test_exchange_domain.f90 time_stepping.o newton_predictor.o $(filter-out MHDG.o Convergence.o %_check.o time_stepping.o newton_predictor.o,$(shell printf '%s\n' *.o)) -o exchange_domain_check $(LIB)

check-exchange-domain : exchange_domain_check
	OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 ./exchange_domain_check

# Fresh production coefficients and face assembly; no solver run.
check-stabilization : physics.o physics_stabilization.o globals.o neutral_flux_limiter.o smooth_transition.o interpolation.o
	python3 ../unit_tests/check_stabilization.py --build-dir .

# Check the production Ohmic source and Jacobian with floating-point traps.
check-ohmic-source : $(PHYSICS_CHECK_OBJECTS) smooth_transition.o
	$(FC) $(FCFLAGS) $(INC) -I. -O0 -fno-fast-math -fcheck=all -ffpe-trap=invalid,zero,overflow ../unit_tests/fortran/test_ohmic_source.f90 $(PHYSICS_CHECK_OBJECTS) smooth_transition.o -Wl,--gc-sections -o ohmic_source_check
	./ohmic_source_check

check-neutral-gamma-transport : $(PHYSICS_CHECK_OBJECTS)
	$(FC) $(FCFLAGS) $(INC) -I. -O0 -fno-fast-math -fcheck=all -ffpe-trap=invalid,zero,overflow ../unit_tests/fortran/test_neutral_gamma_transport.f90 $(PHYSICS_CHECK_OBJECTS) -Wl,--gc-sections -o neutral_gamma_transport_check
	./neutral_gamma_transport_check

# Keep the internal source assembly in the check identical to production.
neutral_source_assembly_routine.F : $(SDIR)/HDG/hdg_ComputeJacobian.f90
	sed -n '/^  !         ASSEMBLY NEUTRAL SOURCE MATRIX/,/^    ENDSUBROUTINE assemblyNeutral/p' $< > $@

check-neutral-energy-source : neutral_source_assembly_routine.F $(PHYSICS_CHECK_OBJECTS)
	$(FC) $(FCFLAGS) $(INC) -I. -O0 -fno-fast-math -fcheck=all -ffpe-trap=invalid,zero,overflow ../unit_tests/fortran/test_neutral_energy_source.f90 $(PHYSICS_CHECK_OBJECTS) -Wl,--gc-sections -o neutral_energy_source_check
	./neutral_energy_source_check

check-neutral-source : neutral_source_assembly_routine.F $(PHYSICS_CHECK_OBJECTS)
	$(FC) $(FCFLAGS) $(INC) -I. -O0 -fno-fast-math -fcheck=all -ffpe-trap=invalid,zero,overflow ../unit_tests/fortran/test_neutral_source.f90 $(PHYSICS_CHECK_OBJECTS) -Wl,--gc-sections -o neutral_source_check
	./neutral_source_check

check-neutral-wall-input : MHDG
	$(FC) $(FCFLAGS) $(INC) -I. ../unit_tests/fortran/test_neutral_wall_input.f90 time_stepping.o newton_predictor.o $(filter-out MHDG.o Convergence.o %_check.o time_stepping.o newton_predictor.o,$(wildcard *.o)) -o neutral_wall_input_check $(LIB)
	python3 ../unit_tests/check_neutral_wall_input.py ./neutral_wall_input_check

check-neutral-wall-diagnostics : MHDG
	$(FC) $(FCFLAGS) $(INC) -I. -O0 -fno-fast-math -fcheck=all -ffpe-trap=invalid,zero,overflow ../unit_tests/fortran/test_neutral_wall_diagnostics.f90 time_stepping.o newton_predictor.o $(filter-out MHDG.o Convergence.o %_check.o time_stepping.o newton_predictor.o,$(wildcard *.o)) -o neutral_wall_diagnostics_check $(LIB)
	python3 ../unit_tests/check_neutral_wall_diagnostics.py ./neutral_wall_diagnostics_check

check-equilibrium-series : equilibrium_series.o heating_series.o
	$(FC) $(FCFLAGS) $(INC) -I. -O0 -fno-fast-math -fcheck=all ../unit_tests/fortran/test_equilibrium_series.f90 equilibrium_series.o heating_series.o rectangular_series_io.o HDF5_io.o input_files.o prec_const.o -o equilibrium_series_check $(LIB)
	python3 ../unit_tests/check_equilibrium_series.py ./equilibrium_series_check

check-moving-3d-field : MHDG
	python3 ../unit_tests/check_moving_3d_field.py ./MHDG-$(MDL)-$(MODE)-$(DIM) $(MODE)

.PHONY: check-circular-mesh
check-circular-mesh : MHDG
	python3 ../unit_tests/check_circular_mesh.py ./MHDG-$(MDL)-$(MODE)-$(DIM) $(MODE)

.PHONY: check-gaussian-sources
check-gaussian-sources : MHDG
	$(FC) $(FCFLAGS) $(INC) -I. -O0 -fno-fast-math -fcheck=all ../unit_tests/fortran/test_gaussian_sources.f90 $(filter-out MHDG.o Convergence.o %_check.o,$(shell printf '%s ' *.o)) -o gaussian_sources_check $(LIB)
	python3 ../unit_tests/check_gaussian_sources.py ./gaussian_sources_check $(MODE) $(MDL) $(DIM)

check-me-restart : MHDG
	$(FC) $(FCFLAGS) $(INC) -I. -O0 -fno-fast-math -fcheck=all ../unit_tests/fortran/test_me_restart.f90 time_stepping.o newton_predictor.o $(filter-out MHDG.o Convergence.o %_check.o time_stepping.o newton_predictor.o,$(wildcard *.o)) -o me_restart_check $(LIB)
	python3 ../unit_tests/check_me_restart.py ./me_restart_check $(MODE)

check-density-chord : density_chord_check
	python3 ../unit_tests/check_density_chord.py ./density_chord_check $(MODE)

density_chord_check : MHDG ../unit_tests/fortran/test_density_chord.f90
	# Expand object filenames after the solver build, including on a clean tree.
	$(FC) $(FCFLAGS) $(INC) -I. -O0 -fno-fast-math -fcheck=all ../unit_tests/fortran/test_density_chord.f90 time_stepping.o newton_predictor.o $(filter-out MHDG.o Convergence.o %_check.o time_stepping.o newton_predictor.o,$(shell printf '%s ' *.o)) -o density_chord_check $(LIB)

check-adaptivity-estimator : MHDG adaptivity_alignment.o
	$(FC) $(FCFLAGS) $(INC) -I. -O0 -fno-fast-math -fcheck=all ../unit_tests/fortran/test_adaptivity_estimator.f90 adaptivity_alignment.o time_stepping.o newton_predictor.o $(filter-out adaptivity_alignment.o MHDG.o Convergence.o %_check.o time_stepping.o newton_predictor.o,$(wildcard *.o)) -o adaptivity_estimator_check $(LIB)
	python3 ../unit_tests/check_adaptivity_estimator.py ./adaptivity_estimator_check

check-adaptive-transfer-limiter : MHDG
	$(FC) $(FCFLAGS) $(INC) -I. -O0 -fno-fast-math -fcheck=all ../unit_tests/fortran/test_adaptive_transfer_limiter.f90 time_stepping.o newton_predictor.o $(filter-out MHDG.o Convergence.o %_check.o time_stepping.o newton_predictor.o,$(wildcard *.o)) -o adaptive_transfer_limiter_check $(LIB)
	python3 ../unit_tests/check_adaptivity_estimator.py ./adaptive_transfer_limiter_check $(MODE)

check-adaptive-checkpoint : MHDG
	$(FC) $(FCFLAGS) $(INC) -I. -O0 -fno-fast-math -fcheck=all ../unit_tests/fortran/test_adaptive_checkpoint.f90 time_stepping.o newton_predictor.o $(filter-out MHDG.o Convergence.o %_check.o time_stepping.o newton_predictor.o,$(wildcard *.o)) -o adaptive_checkpoint_check $(LIB)
	OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 ./adaptive_checkpoint_check

check-divergence-refinement : MHDG
	$(FC) $(FCFLAGS) $(INC) -I. -O0 -fno-fast-math -fcheck=all ../unit_tests/fortran/test_divergence_refinement.f90 time_stepping.o newton_predictor.o $(filter-out MHDG.o Convergence.o %_check.o time_stepping.o newton_predictor.o,$(wildcard *.o)) -o divergence_refinement_check $(LIB)
	python3 ../unit_tests/check_divergence_refinement.py ./divergence_refinement_check $(MODE)

check-projection-recovery : MHDG
	$(FC) $(FCFLAGS) $(INC) -I. -O0 -fno-fast-math -fcheck=all ../unit_tests/fortran/test_projection_recovery.f90 time_stepping.o newton_predictor.o $(filter-out MHDG.o Convergence.o %_check.o time_stepping.o newton_predictor.o,$(wildcard *.o)) -o projection_recovery_check $(LIB)
	python3 ../unit_tests/check_projection_recovery.py ./projection_recovery_check $(MODE)

check-field-repair : startup_field_repair.o
	$(FC) $(FCFLAGS) $(INC) -I. -O0 -fno-fast-math -fcheck=all ../unit_tests/fortran/test_field_repair.f90 startup_field_repair.o field_repair.o field_repair_geometry.o field_repair_topology.o field_repair_mesh.o field_repair_motion.o adaptivity_field.o adaptivity_mesher.o reference_element.o LinearAlgebra.o gmsh.o HDF5_io.o input_files.o globals.o types.o prec_const.o MPI_OMP.o PrintUtils.o interpolation.o magnetic_topology.o magnetic_geometry_state.o solver_status.o -o field_repair_check $(LIB)
	@dir=$$(mktemp -d) && cd "$$dir" && OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 $(CURDIR)/field_repair_check && $(RM) square.msh && rmdir "$$dir"

check-adaptive-element-limit : MHDG
	$(FC) $(FCFLAGS) $(INC) -I. -O0 -fno-fast-math -fcheck=all ../unit_tests/fortran/test_adaptive_element_limit.f90 time_stepping.o newton_predictor.o $(filter-out MHDG.o Convergence.o %_check.o time_stepping.o newton_predictor.o,$(wildcard *.o)) -o adaptive_element_limit_check $(LIB)
	python3 ../unit_tests/check_adaptive_element_limit.py ./adaptive_element_limit_check $(MODE)

check-linear-solve-status : MHDG
	$(FC) $(FCFLAGS) $(INC) -I. -O0 -fno-fast-math -fcheck=all ../unit_tests/fortran/test_linear_solve_status.f90 time_stepping.o newton_predictor.o $(filter-out MHDG.o Convergence.o %_check.o time_stepping.o newton_predictor.o,$(wildcard *.o)) -o linear_solve_status_check $(LIB)
	OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 ./linear_solve_status_check

hdg_residual_check : MHDG
	$(FC) $(FCFLAGS) $(INC) -I. -O0 -fno-fast-math -fcheck=all ../unit_tests/fortran/test_hdg_residual.f90 time_stepping.o newton_predictor.o $(filter-out MHDG.o Convergence.o %_check.o time_stepping.o newton_predictor.o,$(shell printf '%s\n' *.o)) -o hdg_residual_check $(LIB)

.PHONY : check-hdg-residual
check-hdg-residual : hdg_residual_check
	OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 ./hdg_residual_check

newton_damping_check : MHDG
# Expand after MHDG builds objects; Make's wildcard cache can predate that build.
	$(FC) $(FCFLAGS) $(INC) -I. -O0 -fno-fast-math -fcheck=all ../unit_tests/fortran/test_newton_damping.f90 time_stepping.o newton_predictor.o $(filter-out MHDG.o Convergence.o %_check.o time_stepping.o newton_predictor.o,$(shell printf '%s\n' *.o)) -o newton_damping_check $(LIB)

check-newton-damping : newton_damping_check
	OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=1 ./newton_damping_check

# Exercise the production 2D temperature-model initializer for both flux signs.
check-initial-profile : MHDG
	$(FC) $(FCFLAGS) $(INC) -I. -O0 -fno-fast-math -fcheck=all ../unit_tests/fortran/test_initial_profile.f90 time_stepping.o newton_predictor.o $(filter-out MHDG.o Convergence.o %_check.o time_stepping.o newton_predictor.o,$(wildcard *.o)) -o initial_profile_check $(LIB)
	OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 ./initial_profile_check

include Make.inc/build_provenance.mk
include Make.inc/metis.mk

mod_splines.F : $(SDIR)/Spline/mod_splines.f90
	$(CMP) -s $< $@ || $(CP) -f $< $@

mod_splines.o : mod_splines.F LinearAlgebra.o
	$(FC) -c $(FCFLAGS) $(INC)  $< -o $@

prec_const.F : $(SDIR)/Definitions/prec_const.f90
	$(CMP) -s $< $@ || $(CP) -f $< $@

prec_const.o : prec_const.F
	$(FC) -c $(FCFLAGS) $(INC)  $< -o $@

types.F : $(SDIR)/Definitions/types.f90
	$(CMP) -s $< $@ || $(CP) -f $< $@

types.o : types.F prec_const.o mod_splines.o
	$(FC) -c $(FCFLAGS) $(INC)  $< -o $@

matrices_types.F : $(SDIR)/LinearAlgebra/matrices_types.f90
	$(CMP) -s $< $@ || $(CP) -f $< $@

matrices_types.o : matrices_types.F
	$(FC) -c $(FCFLAGS) $(INC)  $< -o $@

globals.F : $(SDIR)/Definitions/globals.f90
	$(CMP) -s $< $@ || $(CP) -f $< $@

globals.o : globals.F types.o matrices_types.o prec_const.o
	$(FC) -c $(FCFLAGS) $(INC)  $< -o $@

MPI_OMP.F : $(SDIR)/MPI_OMP/MPI_OMP.f90
	$(CMP) -s $< $@ || $(CP) -f $< $@

MPI_OMP.o : MPI_OMP.F globals.o
	$(FC) -c $(FCFLAGS) $(INC)  $< -o $@

smooth_transition.F : $(SDIR)/Utils/smooth_transition.f90
	$(CMP) -s $< $@ || $(CP) -f $< $@

smooth_transition.o : smooth_transition.F prec_const.o
	$(FC) -c $(FCFLAGS) $(INC) $< -o $@

neutral_wall_reflection.F : $(SDIR)/Models/neutral_wall_reflection.f90
	$(CMP) -s $< $@ || $(CP) -f $< $@

neutral_wall_reflection.o : neutral_wall_reflection.F interpolation.o
	$(FC) -c $(FCFLAGS) $(INC) $< -o $@

bohm_boundary.F : $(SDIR)/Models/bohm_boundary.f90
	$(CMP) -s $< $@ || $(CP) -f $< $@

bohm_boundary.o : bohm_boundary.F smooth_transition.o
	$(FC) -c $(FCFLAGS) $(INC) $< -o $@

residual_norm.F : $(SDIR)/Utils/residual_norm.f90
	$(CMP) -s $< $@ || $(CP) -f $< $@

residual_norm.o : residual_norm.F globals.o MPI_OMP.o
	$(FC) -c $(FCFLAGS) $(INC)  $< -o $@

balance_diagnostics.F : $(SDIR)/Utils/Diagnostics/balance_diagnostics.f90
	$(CMP) -s $< $@ || $(CP) -f $< $@

balance_diagnostics.o : balance_diagnostics.F MPI_OMP.o HDF5_io.o
	$(FC) -c $(FCFLAGS) $(INC)  $< -o $@

balance_diagnostics_common.F : $(SDIR)/Utils/Diagnostics/balance_diagnostics_common.f90
	$(CMP) -s $< $@ || $(CP) -f $< $@

balance_diagnostics_common.o : balance_diagnostics_common.F balance_diagnostics.o
	$(FC) -c $(FCFLAGS) $(INC)  $< -o $@

balance_diagnostics_accumulation.F : $(SDIR)/Utils/Diagnostics/balance_diagnostics_accumulation.f90
	$(CMP) -s $< $@ || $(CP) -f $< $@

balance_diagnostics_accumulation.o : balance_diagnostics_accumulation.F balance_diagnostics.o
	$(FC) -c $(FCFLAGS) $(INC)  $< -o $@

balance_diagnostics_bc.F : $(SDIR)/Utils/Diagnostics/balance_diagnostics_bc.f90
	$(CMP) -s $< $@ || $(CP) -f $< $@

balance_diagnostics_bc.o : balance_diagnostics_bc.F balance_diagnostics.o
	$(FC) -c $(FCFLAGS) $(INC)  $< -o $@

balance_diagnostics_reporting.F : $(SDIR)/Utils/Diagnostics/balance_diagnostics_reporting.f90
	$(CMP) -s $< $@ || $(CP) -f $< $@

balance_diagnostics_reporting.o : balance_diagnostics_reporting.F balance_diagnostics.o
	$(FC) -c $(FCFLAGS) $(INC)  $< -o $@

balance_diagnostics_output.F : $(SDIR)/Utils/Diagnostics/balance_diagnostics_output.f90
	$(CMP) -s $< $@ || $(CP) -f $< $@

balance_diagnostics_output.o : balance_diagnostics_output.F balance_diagnostics.o HDF5_io.o
	$(FC) -c $(FCFLAGS) $(INC)  $< -o $@

magnetic_field.F : $(SDIR)/Models/magnetic_field.f90
	$(CMP) -s $< $@ || $(CP) -f $< $@

density_diagnostics.F : $(SDIR)/Utils/Diagnostics/density_diagnostics.f90
	$(CMP) -s $< $@ || $(CP) -f $< $@
density_diagnostics.o : density_diagnostics.F globals.o MPI_OMP.o interpolation.o magnetic_geometry_state.o HDF5_io.o
	$(FC) -c $(FCFLAGS) -fno-finite-math-only $(INC) $< -o $@

magnetic_field.o : magnetic_field.F density_diagnostics.o adaptivity_field.o flux_surface_geometry.o globals.o prec_const.o HDF5_io.o MPI_OMP.o interpolation.o magnetic_topology.o magnetic_geometry_state.o input_files.o equilibrium_series.o rectangular_series_io.o
	$(FC) -c $(FCFLAGS) -fno-finite-math-only $(INC) $< -o $@

flux_surface_geometry.F : $(SDIR)/Models/flux_surface_geometry.f90
	$(CMP) -s $< $@ || $(CP) -f $< $@

flux_surface_geometry.o : flux_surface_geometry.F interpolation.o magnetic_topology.o
	$(FC) -c $(FCFLAGS) $(INC) $< -o $@

magnetic_topology.F : $(SDIR)/Models/magnetic_topology.f90
	$(CMP) -s $< $@ || $(CP) -f $< $@

magnetic_topology.o : magnetic_topology.F interpolation.o
	$(FC) -c $(FCFLAGS) $(INC)  $< -o $@

magnetic_geometry_state.F : $(SDIR)/Models/magnetic_geometry_state.f90
	$(CMP) -s $< $@ || $(CP) -f $< $@

magnetic_geometry_state.o : magnetic_geometry_state.F magnetic_topology.o prec_const.o
	$(FC) -c $(FCFLAGS) $(INC)  $< -o $@

equilibrium_series.F : $(SDIR)/Models/equilibrium_series.f90
	$(CMP) -s $< $@ || $(CP) -f $< $@

equilibrium_series.o : equilibrium_series.F rectangular_series_io.o HDF5_io.o input_files.o prec_const.o
	$(FC) -c $(FCFLAGS) $(INC) -fno-fast-math $< -o $@

rectangular_series_io.F : $(SDIR)/InOut/rectangular_series_io.f90
	$(CMP) -s $< $@ || $(CP) -f $< $@
rectangular_series_io.o : rectangular_series_io.F HDF5_io.o input_files.o prec_const.o
	$(FC) -c $(FCFLAGS) $(INC) -fno-fast-math $< -o $@

heating_series.F : $(SDIR)/Models/heating_series.f90
	$(CMP) -s $< $@ || $(CP) -f $< $@
heating_series.o : heating_series.F rectangular_series_io.o HDF5_io.o input_files.o prec_const.o
	$(FC) -c $(FCFLAGS) $(INC) -fno-fast-math $< -o $@

ADDMOD += gaussian_sources.o
gaussian_sources.F : $(SDIR)/Models/gaussian_sources.f90
	$(CMP) -s $< $@ || $(CP) -f $< $@
gaussian_sources.o : gaussian_sources.F globals.o
	$(FC) -c $(FCFLAGS) $(INC) -fno-fast-math $< -o $@

external_heating.F : $(SDIR)/Models/external_heating.f90
	$(CMP) -s $< $@ || $(CP) -f $< $@
external_heating.o : external_heating.F globals.o prec_const.o MPI_OMP.o interpolation.o heating_series.o input_files.o
	$(FC) -c $(FCFLAGS) $(INC)  $< -o $@

#transport_coefficient_map.F : $(SDIR)/Models/transport_coefficient_map.f90
#	$(CMP) -s $< $@ || $(CP) -f $< $@

#transport_coefficient_map.o : transport_coefficient_map.F globals.o
#	$(FC) -c $(FCFLAGS) $(INC)  $< -o $@

input_files.F : $(SDIR)/InOut/input_files.f90
	$(CMP) -s $< $@ || $(CP) -f $< $@

input_files.o : input_files.F
	$(FC) -c $(FCFLAGS) $(INC) $< -o $@

HDF5_io.F : $(SDIR)/InOut/HDF5_io.f90
	$(CMP) -s $< $@ || $(CP) -f $< $@

HDF5_io.o : HDF5_io.F prec_const.o
	$(FC) -c $(FCFLAGS) $(INC)  $< -o $@

gmsh_io.F : $(SDIR)/InOut/gmsh_io.f90
	$(CMP) -s $< $@ || $(CP) -f $< $@

gmsh_io.o : gmsh_io.F reference_element.o MPI_OMP.o HDF5_io.o PrintUtils.o input_files.o
	$(FC) -c $(FCFLAGS) $(INC)  $< -o $@

matrices_tools.F : $(SDIR)/LinearAlgebra/matrices_tools.f90
	$(CMP) -s $< $@ || $(CP) -f $< $@

matrices_tools.o : matrices_tools.F matrices_types.o MPI_OMP.o
	$(FC) -c $(FCFLAGS) $(INC)  $< -o $@

PrintUtils.F : $(SDIR)/Utils/PrintUtils.f90
	$(CMP) -s $< $@ || $(CP) -f $< $@

PrintUtils.o : PrintUtils.F matrices_types.o MPI_OMP.o
	$(FC) -c $(FCFLAGS) $(INC)  $< -o $@

Communications.F : $(SDIR)/MPI_OMP/Communications.f90
	$(CMP) -s $< $@ || $(CP) -f $< $@

Communications.o : Communications.F MPI_OMP.o preprocess.o PrintUtils.o globals.o magnetic_geometry_state.o
	$(FC) -c $(FCFLAGS) $(INC)  $< -o $@

interpolation.F : $(SDIR)/LinearAlgebra/interpolation.f90
	$(CMP) -s $< $@ || $(CP) -f $< $@

interpolation.o : interpolation.F PrintUtils.o
	$(FC) -c $(FCFLAGS) $(INC)  $< -o $@

adimensionalization.F : $(SDIR)/Models/adimensionalization.f90
	$(CMP) -s $< $@ || $(CP) -f $< $@

adimensionalization.o : adimensionalization.F globals.o MPI_OMP.o
	$(FC) -c $(FCFLAGS) $(INC)  $< -o $@

LinearAlgebra.F : $(SDIR)/LinearAlgebra/LinearAlgebra.f90
	$(CMP) -s $< $@ || $(CP) -f $< $@

LinearAlgebra.o : LinearAlgebra.F
	$(FC) -c $(FCFLAGS) $(INC)  $< -o $@

inout.F : $(SDIR)/InOut/inout.f90
	$(CMP) -s $< $@ || $(CP) -f $< $@

inout.o : inout.F density_diagnostics.o time_stepping.o magnetic_field.o $(BUILD_PROVENANCE_OBJECT) HDF5_io.o flux_surface_transport_data.o transport_models_1d.o globals.o PrintUtils.o LinearAlgebra.o gmsh_io.o MPI_OMP.o Communications.o magnetic_geometry_state.o magnetic_topology.o physics.o neutral_flux_limiter.o balance_diagnostics.o input_files.o
	$(FC) -c $(FCFLAGS) -fno-finite-math-only $(INC)  $< -o $@

Debug.F : $(SDIR)/Utils/Debug.f90
	$(CMP) -s $< $@ || $(CP) -f $< $@

Debug.o : Debug.F globals.o PrintUtils.o inout.o
	$(FC) -c $(FCFLAGS) $(INC)  $< -o $@

neutral_flux_limiter.F : $(SDIR)/Models/neutral_flux_limiter.f90
	$(CMP) -s $< $@ || $(CP) -f $< $@

neutral_flux_limiter.o : neutral_flux_limiter.F
	$(FC) -c $(FCFLAGS) $(INC) $< -o $@

physics_stabilization.F : $(SDIR)/Models/NGammaTiTe/physics_stabilization.f90
	$(CMP) -s $< $@ || $(CP) -f $< $@

physics_stabilization.o : physics_stabilization.F physics.o
	$(FC) -c $(FCFLAGS) $(INC) $< -o $@

heat_fluxes.F : $(SDIR)/Models/NGammaTiTe/heat_fluxes/heat_fluxes.f90
	$(CMP) -s $< $@ || $(CP) -f $< $@

heat_fluxes.o : heat_fluxes.F physics.o flux_surface_geometry.o
	$(FC) -c $(FCFLAGS) $(INC) $< -o $@

heat_flux_classical.F : $(SDIR)/Models/NGammaTiTe/heat_fluxes/classical.f90
	$(CMP) -s $< $@ || $(CP) -f $< $@

heat_flux_classical.o : heat_flux_classical.F heat_fluxes.o
	$(FC) -c $(FCFLAGS) $(INC) $< -o $@

heat_flux_core_corrections.F : $(SDIR)/Models/NGammaTiTe/heat_fluxes/core_corrections.f90
	$(CMP) -s $< $@ || $(CP) -f $< $@

heat_flux_core_corrections.o : heat_flux_core_corrections.F heat_fluxes.o prec_const.o
	$(FC) -c $(FCFLAGS) $(INC) $< -o $@

heat_flux_free_streaming.F : $(SDIR)/Models/NGammaTiTe/heat_fluxes/free_streaming.f90
	$(CMP) -s $< $@ || $(CP) -f $< $@

heat_flux_free_streaming.o : heat_flux_free_streaming.F heat_fluxes.o
	$(FC) -c $(FCFLAGS) $(INC) $< -o $@

physics.F : $(SDIR)/Models/$(RMDL)/physics.f90
	$(CMP) -s $< $@ || $(CP) -f $< $@

IMPURITY_RADIATION_OBJECT =
ifeq ($(RMDL),NGammaTiTe)
IMPURITY_RADIATION_OBJECT = impurity_radiation.o

impurity_radiation.F : $(SDIR)/Models/$(RMDL)/impurity_radiation/impurity_radiation.f90
	$(CMP) -s $< $@ || $(CP) -f $< $@

impurity_radiation.o : impurity_radiation.F globals.o
	$(FC) -c $(FCFLAGS) $(INC)  $< -o $@
endif

physics.o : physics.F globals.o magnetic_field.o neutral_flux_limiter.o $(IMPURITY_RADIATION_OBJECT) smooth_transition.o adimensionalization.o solver_status.o
	$(FC) -c $(FCFLAGS) $(INC)  $< -o $@

ifeq ($(PASTIX),$(LIB_YES))
solve_pastix.F : $(SDIR)/LinearAlgebra/solve_pastix.f90
	$(CMP) -s $< $@ || $(CP) -f $< $@

solve_pastix.o : solve_pastix.F matrices_types.o matrices_tools.o globals.o types.o MPI_OMP.o
	$(FC) -c $(FCFLAGS) $(INC)  $< -o $@
endif

ifeq ($(PETSC),$(LIB_YES))
solve_petsc.F : $(SDIR)/LinearAlgebra/solve_petsc.f90
	$(CMP) -s $< $@ || $(CP) -f $< $@

solve_petsc.o : solve_petsc.F matrices_types.o matrices_tools.o globals.o types.o initialization.o reference_element.o LinearAlgebra.o
	$(FC) -c $(FCFLAGS) $(INC)  $< -o $@
endif

ifeq ($(PSBLMG),$(LIB_YES))
solve_psblas.F : $(SDIR)/LinearAlgebra/solve_psblas.f90
	$(CMP) -s $< $@ || $(CP) -f $< $@

solve_psblas.o : solve_psblas.F matrices_types.o matrices_tools.o globals.o types.o
	$(FC) -c $(FCFLAGS) $(INC)  $< -o $@
else ifeq ($(PSBLAS),$(LIB_YES))
solve_psblas.F : $(SDIR)/LinearAlgebra/solve_psblas.f90
	$(CMP) -s $< $@ || $(CP) -f $< $@

solve_psblas.o : solve_psblas.F matrices_types.o matrices_tools.o globals.o types.o
	$(FC) -c $(FCFLAGS) $(INC)  $< -o $@
endif

read_input.F : $(SDIR)/InOut/read_input.f90
	$(CMP) -s $< $@ || $(CP) -f $< $@

read_input.o : read_input.F $(SDIR)/InOut/namelist_defaults.inc transport_models_1d_config.o density_diagnostics.o hdg_Residual.o adimensionalization.o prec_const.o globals.o MPI_OMP.o neutral_flux_limiter.o balance_diagnostics.o solver_status.o $(METIS_CONFIG_FILE)
	$(FC) -c $(FCFLAGS) -fno-finite-math-only -I$(SDIR)/InOut $(INC) $(METIS_DEFINES) $< -o $@

reference_element.F : $(SDIR)/HDG/reference_element.f90
	$(CMP) -s $< $@ || $(CP) -f $< $@

reference_element.o : reference_element.F globals.o LinearAlgebra.o PrintUtils.o MPI_OMP.o HDF5_io.o $(SDIR)/HDG/triangle_fekete_nodes.inc
	$(FC) -c $(FCFLAGS) $(INC) -I$(SDIR)/HDG $< -o $@

preprocess.F : $(SDIR)/HDG/preprocess.f90
	$(CMP) -s $< $@ || $(CP) -f $< $@

preprocess.o : preprocess.F globals.o PrintUtils.o types.o MPI_OMP.o
	$(FC) -c $(FCFLAGS) $(INC)  $< -o $@

flux_surface_transport_data.F : $(TRANSPORT_1D_DIR)/flux_surface_transport_data.f90
	$(CMP) -s $< $@ || $(CP) -f $< $@

flux_surface_transport_data.o : flux_surface_transport_data.F globals.o MPI_OMP.o HDF5_io.o interpolation.o magnetic_geometry_state.o transport_models_1d_config.o
	$(FC) -c $(FCFLAGS) $(INC)  $< -o $@

transport_models_1d_config.F : $(TRANSPORT_1D_DIR)/transport_models_1d_config.f90
	$(CMP) -s $< $@ || $(CP) -f $< $@

transport_models_1d_config.o : transport_models_1d_config.F magnetic_topology.o
	$(FC) -c $(FCFLAGS) -fno-finite-math-only $(INC) $< -o $@

transport_models_1d_derived.F : $(TRANSPORT_1D_DIR)/transport_models_1d_derived.f90
	$(CMP) -s $< $@ || $(CP) -f $< $@

transport_models_1d_derived.o : transport_models_1d_derived.F
	$(FC) -c $(FCFLAGS) $(INC)  $< -o $@

transport_models_1d.F : $(TRANSPORT_1D_DIR)/transport_models_1d.f90
	$(CMP) -s $< $@ || $(CP) -f $< $@

transport_models_1d.o : transport_models_1d.F transport_models_1d_config.o transport_models_1d_derived.o flux_surface_transport_data.o globals.o physics.o smooth_transition.o
	$(FC) -c $(FCFLAGS) $(INC)  $< -o $@

transport_models_1d_update.F : $(TRANSPORT_1D_DIR)/transport_models_1d_update.f90
	$(CMP) -s $< $@ || $(CP) -f $< $@

transport_models_1d_update.o : transport_models_1d_update.F magnetic_geometry_state.o transport_models_1d.o flux_surface_transport_data.o globals.o physics.o
	$(FC) -c $(FCFLAGS) $(INC)  $< -o $@

transport_models_1d_diffusion_bohm_gyrobohm.F : $(TRANSPORT_1D_DIR)/transport_models_1d_diffusion_bohm_gyrobohm.f90
	$(CMP) -s $< $@ || $(CP) -f $< $@

transport_models_1d_diffusion_bohm_gyrobohm.o : transport_models_1d_diffusion_bohm_gyrobohm.F transport_models_1d.o flux_surface_transport_data.o globals.o physics.o
	$(FC) -c $(FCFLAGS) $(INC)  $< -o $@

transport_models_1d_common.F : $(TRANSPORT_1D_DIR)/transport_models_1d_common.f90
	$(CMP) -s $< $@ || $(CP) -f $< $@

transport_models_1d_common.o : transport_models_1d_common.F transport_models_1d.o flux_surface_transport_data.o globals.o physics.o interpolation.o magnetic_geometry_state.o MPI_OMP.o
	$(FC) -c $(FCFLAGS) -fno-finite-math-only $(INC) $< -o $@

transport_models_1d_io.F : $(TRANSPORT_1D_DIR)/transport_models_1d_io.f90
	$(CMP) -s $< $@ || $(CP) -f $< $@

transport_models_1d_io.o : transport_models_1d_io.F transport_models_1d.o flux_surface_transport_data.o globals.o physics.o
	$(FC) -c $(FCFLAGS) $(INC) -fno-fast-math $< -o $@

transport_models_1d_runtime.F : $(TRANSPORT_1D_DIR)/transport_models_1d_runtime.f90
	$(CMP) -s $< $@ || $(CP) -f $< $@

transport_models_1d_runtime.o : transport_models_1d_runtime.F transport_models_1d.o flux_surface_transport_data.o globals.o physics.o interpolation.o magnetic_geometry_state.o
	$(FC) -c $(FCFLAGS) $(INC)  $< -o $@

transport_models_1d_pinch.F : $(TRANSPORT_1D_DIR)/transport_models_1d_pinch.f90
	$(CMP) -s $< $@ || $(CP) -f $< $@

transport_models_1d_pinch.o : transport_models_1d_pinch.F transport_models_1d.o flux_surface_transport_data.o globals.o physics.o
	$(FC) -c $(FCFLAGS) $(INC)  $< -o $@

analytical.F : $(SDIR)/Models/$(RMDL)/analytical.f90
	$(CMP) -s $< $@ || $(CP) -f $< $@

analytical.o : analytical.F globals.o physics.o prec_const.o PrintUtils.o
	$(FC) -c $(FCFLAGS) $(INC)  $< -o $@

time_stepping.F : $(SDIR)/HDG/time_stepping.f90
	$(CMP) -s $< $@ || $(CP) -f $< $@

time_stepping.o : time_stepping.F globals.o rectangular_series_io.o
	$(FC) -c $(FCFLAGS) $(INC) $< -o $@

newton_predictor.F : $(SDIR)/HDG/newton_predictor.f90
	$(CMP) -s $< $@ || $(CP) -f $< $@

newton_predictor.o : newton_predictor.F
	$(FC) -c $(FCFLAGS) $(INC) $< -o $@

initialization.F : $(SDIR)/HDG/initialization.f90
	$(CMP) -s $< $@ || $(CP) -f $< $@

initialization.o : initialization.F analytical.o globals.o physics.o MPI_OMP.o PrintUtils.o magnetic_geometry_state.o
	$(FC) -c $(FCFLAGS) $(INC)  $< -o $@

hdg_PrecalculatedFirstEquation.F : $(SDIR)/HDG/hdg_PrecalculatedFirstEquation.f90
	$(CMP) -s $< $@ || $(CP) -f $< $@

hdg_PrecalculatedFirstEquation.o : hdg_PrecalculatedFirstEquation.F globals.o LinearAlgebra.o MPI_OMP.o
	$(FC) -c $(FCFLAGS) $(INC)  $< -o $@

hdg_Stabilization.F : $(SDIR)/HDG/hdg_Stabilization.f90
	$(CMP) -s $< $@ || $(CP) -f $< $@

hdg_Stabilization.o : hdg_Stabilization.F
	$(FC) -c $(FCFLAGS) $(INC) $< -o $@

hdg_ComputeJacobian.F : $(SDIR)/HDG/hdg_ComputeJacobian.f90
	$(CMP) -s $< $@ || $(CP) -f $< $@

hdg_ComputeJacobian.o : hdg_ComputeJacobian.F gaussian_sources.o globals.o analytical.o LinearAlgebra.o physics.o hdg_LimitingTechniques.o balance_diagnostics.o hdg_Stabilization.o transport_models_1d.o
	$(FC) -c $(FCFLAGS) $(INC)  $< -o $@

hdg_Residual.F : $(SDIR)/HDG/hdg_Residual.f90
	$(CMP) -s $< $@ || $(CP) -f $< $@

hdg_Residual.o : hdg_Residual.F globals.o MPI_OMP.o LinearAlgebra.o solver_status.o
	$(FC) -c $(FCFLAGS) $(INC) $< -o $@

hdg_Mapping.F : $(SDIR)/HDG/hdg_Mapping.f90
	$(CMP) -s $< $@ || $(CP) -f $< $@

hdg_Mapping.o : hdg_Mapping.F globals.o LinearAlgebra.o MPI_OMP.o
	$(FC) -c $(FCFLAGS) $(INC)  $< -o $@

hdg_BC.F : $(SDIR)/HDG/hdg_BC.f90
	$(CMP) -s $< $@ || $(CP) -f $< $@

hdg_BC.o : hdg_BC.F density_diagnostics.o globals.o analytical.o LinearAlgebra.o physics.o balance_diagnostics.o bohm_boundary.o neutral_wall_reflection.o hdg_Stabilization.o initialization.o transport_models_1d.o
	$(FC) -c $(FCFLAGS) $(INC)  $< -o $@

hdg_Assembly.F : $(SDIR)/HDG/hdg_Assembly.f90
	$(CMP) -s $< $@ || $(CP) -f $< $@

hdg_Assembly.o : hdg_Assembly.F globals.o matrices_types.o LinearAlgebra.o PrintUtils.o Debug.o MPI_OMP.o
	$(FC) -c $(FCFLAGS) $(INC)  $< -o $@

hdg_LimitingTechniques.F : $(SDIR)/HDG/hdg_LimitingTechniques.f90
	$(CMP) -s $< $@ || $(CP) -f $< $@

hdg_LimitingTechniques.o : hdg_LimitingTechniques.F globals.o PrintUtils.o LinearAlgebra.o MPI_OMP.o reference_element.o physics.o
	$(FC) -c $(FCFLAGS) $(INC)  $< -o $@

solver_status.F : $(SDIR)/LinearAlgebra/solver_status.f90
	$(CMP) -s $< $@ || $(CP) -f $< $@

solver_status.o : solver_status.F MPI_OMP.o
	$(FC) -c $(FCFLAGS) -fno-finite-math-only $(INC) $< -o $@

solve_global_system.F : $(SDIR)/HDG/solve_global_system.f90
	$(CMP) -s $< $@ || $(CP) -f $< $@

solve_global_system.o : solve_global_system.F solver_status.o globals.o Communications.o MPI_OMP.o LinearAlgebra.o $(ADDMODSOLV)
	$(FC) -c $(FCFLAGS) $(INC)  $< -o $@

domain_decomposition.F : $(SDIR)/MPI_OMP/domain_decomposition.f90
	$(CMP) -s $< $@ || $(CP) -f $< $@

domain_decomposition.o : domain_decomposition.F globals.o MPI_OMP.o preprocess.o adaptivity_common.o PrintUtils.o $(METIS_CONFIG_FILE)
	$(FC) -c $(FCFLAGS) $(INC) $(METIS_DEFINES) $< -o $@

compute_element_solution.F : $(SDIR)/HDG/compute_element_solution.f90
	$(CMP) -s $< $@ || $(CP) -f $< $@

compute_element_solution.o : compute_element_solution.F globals.o LinearAlgebra.o MPI_OMP.o PrintUtils.o
	$(FC) -c $(FCFLAGS) $(INC)  $< -o $@

Postprocess.F : $(SDIR)/InOut/Postprocess.f90
	$(CMP) -s $< $@ || $(CP) -f $< $@

Postprocess.o : Postprocess.F globals.o analytical.o PrintUtils.o LinearAlgebra.o
	$(FC) -c $(FCFLAGS) $(INC)  $< -o $@

gmsh.F : $(MHDG_GMSH_DIR)/include/gmsh.f90
	$(CMP) -s $< $@ || $(CP) -f $< $@
#-ffree-form for gfortran, -free for intel
gmsh.o : gmsh.F
	$(FC) -c -O3 -ffree-form  $(INC)  $< -o $@

adaptivity_transfer_limiter.F : $(SDIR)/Adaptivity/adaptivity_transfer_limiter.f90
	$(CMP) -s $< $@ || $(CP) -f $< $@

adaptivity_transfer_limiter.o : adaptivity_transfer_limiter.F physics.o reference_element.o LinearAlgebra.o solver_status.o
	$(FC) -c $(FCFLAGS) -fno-finite-math-only $(INC) $< -o $@

adaptivity_field.F : $(SDIR)/Adaptivity/field_repair/adaptivity_field.f90
	$(CMP) -s $< $@ || $(CP) -f $< $@

adaptivity_field.o : adaptivity_field.F magnetic_geometry_state.o interpolation.o globals.o
	$(FC) -c $(FCFLAGS) -fno-finite-math-only $(INC) $< -o $@

adaptivity_mesher.F : $(SDIR)/Adaptivity/adaptivity_mesher.f90
	$(CMP) -s $< $@ || $(CP) -f $< $@

adaptivity_mesher.o : adaptivity_mesher.F gmsh.o solver_status.o reference_element.o LinearAlgebra.o
	$(FC) -c $(FCFLAGS) -fno-finite-math-only $(INC) $< -o $@

startup_field_repair.F : $(SDIR)/Adaptivity/field_repair/startup_field_repair.f90
	$(CMP) -s $< $@ || $(CP) -f $< $@

startup_field_repair.o : startup_field_repair.F field_repair.o gmsh.o globals.o
	$(FC) -c $(FCFLAGS) -fno-finite-math-only $(INC) $< -o $@

field_repair.F : $(SDIR)/Adaptivity/field_repair/field_repair.f90
	$(CMP) -s $< $@ || $(CP) -f $< $@

field_repair.o : field_repair.F field_repair_geometry.o field_repair_topology.o field_repair_mesh.o field_repair_motion.o adaptivity_field.o solver_status.o
	$(FC) -c $(FCFLAGS) -fno-finite-math-only $(INC) $< -o $@

field_repair_motion.F : $(SDIR)/Adaptivity/field_repair/field_repair_motion.f90
	$(CMP) -s $< $@ || $(CP) -f $< $@

field_repair_motion.o : field_repair_motion.F field_repair_geometry.o field_repair_topology.o globals.o
	$(FC) -c $(FCFLAGS) -fno-finite-math-only $(INC) $< -o $@

field_repair_geometry.F : $(SDIR)/Adaptivity/field_repair/field_repair_geometry.f90
	$(CMP) -s $< $@ || $(CP) -f $< $@

field_repair_geometry.o : field_repair_geometry.F adaptivity_mesher.o reference_element.o LinearAlgebra.o globals.o
	$(FC) -c $(FCFLAGS) -fno-finite-math-only $(INC) $< -o $@

field_repair_topology.F : $(SDIR)/Adaptivity/field_repair/field_repair_topology.f90
	$(CMP) -s $< $@ || $(CP) -f $< $@

field_repair_topology.o : field_repair_topology.F field_repair_geometry.o
	$(FC) -c $(FCFLAGS) -fno-finite-math-only $(INC) $< -o $@

field_repair_mesh.F : $(SDIR)/Adaptivity/field_repair/field_repair_mesh.f90
	$(CMP) -s $< $@ || $(CP) -f $< $@

field_repair_mesh.o : field_repair_mesh.F field_repair_geometry.o field_repair_topology.o
	$(FC) -c $(FCFLAGS) -fno-finite-math-only $(INC) $< -o $@

adaptivity_common.F : $(SDIR)/Adaptivity/adaptivity_common.f90
	$(CMP) -s $< $@ || $(CP) -f $< $@

adaptivity_common.o : adaptivity_common.F field_repair.o adaptivity_mesher.o solver_status.o physics.o mod_splines.o globals.o gmsh.o reference_element.o LinearAlgebra.o gmsh_io.o inout.o
	$(FC) -c $(FCFLAGS) $(INC)  $< -o $@

adaptivity_alignment.F : $(SDIR)/Adaptivity/adaptivity_alignment.f90
	$(CMP) -s $< $@ || $(CP) -f $< $@

adaptivity_alignment.o : adaptivity_alignment.F globals.o reference_element.o physics.o
	$(FC) -c $(FCFLAGS) $(INC) $< -o $@

element_mapping.F : $(SDIR)/Adaptivity/element_mapping.f90
	$(CMP) -s $< $@ || $(CP) -f $< $@

element_mapping.o : element_mapping.F globals.o reference_element.o LinearAlgebra.o
	$(FC) -c $(FCFLAGS) $(INC)  $< -o $@

adaptivity_projection.F : $(SDIR)/Adaptivity/adaptivity_projection.f90
	$(CMP) -s $< $@ || $(CP) -f $< $@

adaptivity_projection.o : adaptivity_projection.F globals.o MPI_OMP.o element_mapping.o reference_element.o
	$(FC) -c $(FCFLAGS) $(INC)  $< -o $@

adaptivity_indicator.F : $(SDIR)/Adaptivity/adaptivity_indicator.f90
	$(CMP) -s $< $@ || $(CP) -f $< $@

adaptivity_indicator.o : adaptivity_indicator.F preprocess.o globals.o gmsh.o adaptivity_common.o reference_element.o inout.o physics.o Communications.o MPI_OMP.o
	$(FC) -c $(FCFLAGS) $(INC)  $< -o $@

adaptivity_estimator.F : $(SDIR)/Adaptivity/adaptivity_estimator.f90
	$(CMP) -s $< $@ || $(CP) -f $< $@

adaptivity_estimator.o : adaptivity_estimator.F globals.o gmsh.o adaptivity_common.o mod_splines.o reference_element.o MPI_OMP.o Communications.o preprocess.o gmsh_io.o physics.o LinearAlgebra.o
	$(FC) -c $(FCFLAGS) $(INC)  $< -o $@

adaptivity_general.F : $(SDIR)/Adaptivity/adaptivity_general.f90
	$(CMP) -s $< $@ || $(CP) -f $< $@

adaptivity_general.o : adaptivity_general.F adaptivity_alignment.o solver_status.o MPI_OMP.o Communications.o globals.o adaptivity_common.o adaptivity_indicator.o adaptivity_estimator.o
	$(FC) -c $(FCFLAGS) $(INC)  $< -o $@

Main_utils.F : $(SDIR)/Utils/Main_utils.f90
	$(CMP) -s $< $@ || $(CP) -f $< $@

Main_utils.o : Main_utils.F startup_field_repair.o adaptivity_transfer_limiter.o newton_predictor.o solver_status.o hdg_PrecalculatedFirstEquation.o hdg_ComputeJacobian.o hdg_BC.o hdg_Mapping.o hdg_Assembly.o solve_global_system.o compute_element_solution.o adaptivity_indicator.o residual_norm.o external_heating.o inout.o gmsh_io.o adaptivity_general.o adaptivity_projection.o reference_element.o preprocess.o MPI_OMP.o PrintUtils.o Debug.o initialization.o time_stepping.o Communications.o domain_decomposition.o hdg_LimitingTechniques.o Postprocess.o $(ADDMODSOLV) input_files.o hdg_Residual.o
	$(FC) -c $(FCFLAGS) $(INC)  $< -o $@

MHDG.F : $(SDIR)/MHDG.f90
	$(CMP) -s $< $@ || $(CP) -f $< $@

MHDG.o : MHDG.F hdg_Residual.o MPI_OMP.o Main_utils.o solver_status.o read_input.o hdg_PrecalculatedFirstEquation.o
	$(FC) -c $(FCFLAGS) $(INC)  $< -o $@

Convergence.F : $(SDIR)/Convergence.f90
	$(CMP) -s $< $@ || $(CP) -f $< $@

Convergence.o : Convergence.F hdg_Residual.o solver_status.o read_input.o hdg_PrecalculatedFirstEquation.o hdg_ComputeJacobian.o hdg_BC.o hdg_Mapping.o hdg_Assembly.o solve_global_system.o compute_element_solution.o residual_norm.o inout.o gmsh_io.o reference_element.o MPI_OMP.o PrintUtils.o Debug.o initialization.o Postprocess.o
	$(FC) -c $(FCFLAGS) $(INC)  $< -o $@

MHDG-$(MDL)-$(MODE)-$(DIM) : newton_predictor.o solver_status.o equilibrium_series.o heating_series.o rectangular_series_io.o input_files.o Main_utils.o adaptivity_transfer_limiter.o hdg_Residual.o residual_norm.o MPI_OMP.o $(BALANCE_DIAGNOSTICS_OBJECTS) density_diagnostics.o bohm_boundary.o neutral_wall_reflection.o smooth_transition.o matrices_types.o interpolation.o magnetic_topology.o magnetic_geometry_state.o PrintUtils.o prec_const.o types.o globals.o adimensionalization.o Debug.o LinearAlgebra.o flux_surface_geometry.o $(HEAT_FLUX_OBJECTS) adaptivity_field.o magnetic_field.o external_heating.o $(IMPURITY_RADIATION_OBJECT) neutral_flux_limiter.o physics.o physics_stabilization.o read_input.o HDF5_io.o $(BUILD_PROVENANCE_OBJECT) flux_surface_transport_data.o transport_models_1d_config.o transport_models_1d_derived.o transport_models_1d.o transport_models_1d_update.o transport_models_1d_diffusion_bohm_gyrobohm.o transport_models_1d_common.o transport_models_1d_pinch.o transport_models_1d_io.o transport_models_1d_runtime.o inout.o gmsh_io.o gmsh.o reference_element.o preprocess.o analytical.o initialization.o time_stepping.o element_mapping.o adaptivity_projection.o hdg_PrecalculatedFirstEquation.o hdg_ComputeJacobian.o hdg_Stabilization.o  $(ADDMOD) hdg_Mapping.o hdg_BC.o hdg_Assembly.o solve_global_system.o compute_element_solution.o adaptivity_mesher.o field_repair_geometry.o field_repair_topology.o field_repair_mesh.o field_repair_motion.o field_repair.o startup_field_repair.o adaptivity_alignment.o adaptivity_general.o adaptivity_common.o mod_splines.o adaptivity_estimator.o adaptivity_indicator.o  domain_decomposition.o MHDG.o
	$(FC) $(FCFLAGS) newton_predictor.o solver_status.o equilibrium_series.o heating_series.o rectangular_series_io.o input_files.o Main_utils.o adaptivity_transfer_limiter.o hdg_Residual.o residual_norm.o MPI_OMP.o $(BALANCE_DIAGNOSTICS_OBJECTS) density_diagnostics.o bohm_boundary.o neutral_wall_reflection.o smooth_transition.o matrices_types.o interpolation.o magnetic_topology.o magnetic_geometry_state.o PrintUtils.o prec_const.o types.o globals.o adimensionalization.o Debug.o LinearAlgebra.o flux_surface_geometry.o $(HEAT_FLUX_OBJECTS) adaptivity_field.o magnetic_field.o external_heating.o $(IMPURITY_RADIATION_OBJECT) neutral_flux_limiter.o physics.o physics_stabilization.o read_input.o HDF5_io.o $(BUILD_PROVENANCE_OBJECT) flux_surface_transport_data.o transport_models_1d_config.o transport_models_1d_derived.o transport_models_1d.o transport_models_1d_update.o transport_models_1d_diffusion_bohm_gyrobohm.o transport_models_1d_common.o transport_models_1d_pinch.o transport_models_1d_io.o transport_models_1d_runtime.o inout.o gmsh_io.o gmsh.o reference_element.o preprocess.o analytical.o initialization.o time_stepping.o element_mapping.o adaptivity_projection.o hdg_PrecalculatedFirstEquation.o hdg_ComputeJacobian.o hdg_Stabilization.o  Postprocess.o $(ADDMOD) hdg_Mapping.o hdg_BC.o hdg_Assembly.o  solve_global_system.o compute_element_solution.o mod_splines.o adaptivity_mesher.o field_repair_geometry.o field_repair_topology.o field_repair_mesh.o field_repair_motion.o field_repair.o startup_field_repair.o adaptivity_alignment.o adaptivity_general.o adaptivity_common.o adaptivity_indicator.o adaptivity_estimator.o domain_decomposition.o MHDG.o -o MHDG-$(MDL)-$(MODE)-$(DIM) $(LIB)
	/bin/cp -f MHDG-$(MDL)-$(MODE)-$(DIM) ../test/
#	/bin/cp -f MHDG-$(MDL)-$(MODE)-$(DIM) ../test_anal/
#	/bin/cp -f MHDG-$(MDL)-$(MODE)-$(DIM) ../test_psblas/
	@echo ' '
	@echo '===================================================='
	@echo ' Executable done : $@'
	$(if $(METIS_BUILD_SUMMARY),@printf ' %s\n' '$(METIS_BUILD_SUMMARY)')
	@echo '===================================================='
	@echo ' '

Convergence-$(MDL)-$(DIM) : solver_status.o equilibrium_series.o heating_series.o rectangular_series_io.o input_files.o hdg_Residual.o residual_norm.o MPI_OMP.o $(BALANCE_DIAGNOSTICS_OBJECTS) density_diagnostics.o bohm_boundary.o neutral_wall_reflection.o smooth_transition.o matrices_types.o interpolation.o magnetic_topology.o magnetic_geometry_state.o PrintUtils.o prec_const.o types.o globals.o adimensionalization.o Debug.o LinearAlgebra.o flux_surface_geometry.o $(HEAT_FLUX_OBJECTS) adaptivity_field.o magnetic_field.o external_heating.o $(IMPURITY_RADIATION_OBJECT) neutral_flux_limiter.o physics.o physics_stabilization.o read_input.o HDF5_io.o $(BUILD_PROVENANCE_OBJECT) flux_surface_transport_data.o transport_models_1d_config.o transport_models_1d_derived.o transport_models_1d.o transport_models_1d_update.o transport_models_1d_diffusion_bohm_gyrobohm.o transport_models_1d_common.o transport_models_1d_pinch.o transport_models_1d_io.o transport_models_1d_runtime.o inout.o gmsh_io.o gmsh.o reference_element.o preprocess.o analytical.o initialization.o time_stepping.o hdg_PrecalculatedFirstEquation.o hdg_ComputeJacobian.o hdg_Stabilization.o  $(ADDMOD) hdg_Mapping.o hdg_BC.o hdg_Assembly.o solve_global_system.o compute_element_solution.o adaptivity_mesher.o field_repair_geometry.o field_repair_topology.o field_repair_mesh.o field_repair_motion.o field_repair.o startup_field_repair.o adaptivity_alignment.o adaptivity_general.o adaptivity_common.o adaptivity_estimator.o adaptivity_indicator.o mod_splines.o Convergence.o
	$(FC) $(FCFLAGS) $(OBJS) solver_status.o equilibrium_series.o heating_series.o rectangular_series_io.o input_files.o hdg_Residual.o residual_norm.o MPI_OMP.o $(BALANCE_DIAGNOSTICS_OBJECTS) density_diagnostics.o bohm_boundary.o neutral_wall_reflection.o smooth_transition.o matrices_types.o interpolation.o magnetic_topology.o magnetic_geometry_state.o PrintUtils.o prec_const.o types.o globals.o adimensionalization.o Debug.o LinearAlgebra.o flux_surface_geometry.o $(HEAT_FLUX_OBJECTS) adaptivity_field.o magnetic_field.o external_heating.o $(IMPURITY_RADIATION_OBJECT) neutral_flux_limiter.o physics.o physics_stabilization.o read_input.o HDF5_io.o $(BUILD_PROVENANCE_OBJECT) flux_surface_transport_data.o transport_models_1d_config.o transport_models_1d_derived.o transport_models_1d.o transport_models_1d_update.o transport_models_1d_diffusion_bohm_gyrobohm.o transport_models_1d_common.o transport_models_1d_pinch.o transport_models_1d_io.o transport_models_1d_runtime.o inout.o gmsh_io.o gmsh.o reference_element.o preprocess.o analytical.o initialization.o time_stepping.o hdg_PrecalculatedFirstEquation.o hdg_ComputeJacobian.o hdg_Stabilization.o  Postprocess.o $(ADDMOD) hdg_Mapping.o hdg_BC.o hdg_Assembly.o  solve_global_system.o compute_element_solution.o adaptivity_mesher.o field_repair_geometry.o field_repair_topology.o field_repair_mesh.o field_repair_motion.o field_repair.o startup_field_repair.o adaptivity_alignment.o adaptivity_general.o adaptivity_common.o adaptivity_estimator.o adaptivity_indicator.o mod_splines.o Convergence.o -o Convergence-$(MDL)-$(MODE)-$(DIM) $(LIB)
	/bin/cp -f Convergence-$(MDL)-$(MODE)-$(DIM) ../test/
#	/bin/cp -f Convergence-$(MDL)-$(MODE)-$(DIM) ../test_anal/

#MHDG-$(MDL)-$(MODE)-$(DIM) : MPI_OMP.o matrices_types.o interpolation.o PrintUtils.o prec_const.o types.o globals.o adimensionalization.o Debug.o LinearAlgebra.o magnetic_field.o transport_coefficient_map.o physics.o read_input.o HDF5_io.o flux_surface_transport_data.o transport_models_1d.o inout.o reference_element.o preprocess.o analytical.o initialization.o hdg_PrecalculatedFirstEquation.o hdg_ComputeJacobian.o  $(ADDMOD) hdg_Mapping.o hdg_BC.o hdg_Assembly.o solve_global_system.o compute_element_solution.o MHDG.o
#	$(FC) $(FCFLAGS)   MPI_OMP.o matrices_types.o interpolation.o PrintUtils.o prec_const.o types.o globals.o adimensionalization.o Debug.o LinearAlgebra.o magnetic_field.o transport_coefficient_map.o physics.o read_input.o HDF5_io.o flux_surface_transport_data.o transport_models_1d.o inout.o reference_element.o preprocess.o analytical.o initialization.o hdg_PrecalculatedFirstEquation.o hdg_ComputeJacobian.o  Postprocess.o $(ADDMOD) hdg_Mapping.o hdg_BC.o hdg_Assembly.o  solve_global_system.o compute_element_solution.o MHDG.o -o MHDG-$(MDL)-$(MODE)-$(DIM) $(LIB)
#	/bin/cp -f MHDG-$(MDL)-$(MODE)-$(DIM) ../test/
##	/bin/cp -f MHDG-$(MDL)-$(MODE)-$(DIM) ../test_anal/
##	/bin/cp -f MHDG-$(MDL)-$(MODE)-$(DIM) ../test_psblas/
#Convergence-$(MDL)-$(DIM) : MPI_OMP.o matrices_types.o interpolation.o PrintUtils.o prec_const.o types.o globals.o adimensionalization.o Debug.o LinearAlgebra.o magnetic_field.o transport_coefficient_map.o physics.o read_input.o HDF5_io.o flux_surface_transport_data.o transport_models_1d.o inout.o reference_element.o preprocess.o analytical.o initialization.o hdg_PrecalculatedFirstEquation.o hdg_ComputeJacobian.o  $(ADDMOD) hdg_Mapping.o hdg_BC.o hdg_Assembly.o solve_global_system.o compute_element_solution.o Convergence.o
#	$(FC) $(FCFLAGS) $(OBJS) MPI_OMP.o matrices_types.o interpolation.o PrintUtils.o prec_const.o types.o globals.o adimensionalization.o Debug.o LinearAlgebra.o magnetic_field.o transport_coefficient_map.o physics.o read_input.o HDF5_io.o flux_surface_transport_data.o transport_models_1d.o inout.o reference_element.o preprocess.o analytical.o initialization.o hdg_PrecalculatedFirstEquation.o hdg_ComputeJacobian.o  Postprocess.o $(ADDMOD) hdg_Mapping.o hdg_BC.o hdg_Assembly.o  solve_global_system.o compute_element_solution.o Convergence.o -o Convergence-$(MDL)-$(MODE)-$(DIM) $(LIB)
#	/bin/cp -f Convergence-$(MDL)-$(MODE)-$(DIM) ../test/
##	/bin/cp -f Convergence-$(MDL)-$(MODE)-$(DIM) ../test_anal/

#!/bin/bash
# usage:  source init_vars_libs.sh   (before compiling libraries and MHDG)

# ---- Intel oneAPI: compilers (ifx/icx), Intel MPI, MKL ----
export MHDG_ONEAPI_DIR=/opt/intel/oneapi
source $MHDG_ONEAPI_DIR/setvars.sh --force > /dev/null
export MHDG_MKL_DIR=$MKLROOT

# ---- Threads: MPI processes x OpenMP threads (OpenMP in the code) ----
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-4}
# MKL and Pardiso/CPardiso: always 1 thread (forced, independent of OMP_NUM_THREADS).
# MKL does not read PARDISO_NUM_THREADS; the Pardiso count is set by MKL_DOMAIN_NUM_THREADS.
export PARDISO_NUM_THREADS=1
export MKL_NUM_THREADS=1
export MKL_DOMAIN_NUM_THREADS="MKL_DOMAIN_ALL=1, MKL_DOMAIN_PARDISO=1"
export MKL_DYNAMIC=FALSE
export KMP_AFFINITY=granularity=fine,compact,1,0
export I_MPI_PIN_DOMAIN=omp                 # one MPI rank per OMP_NUM_THREADS cores
#export I_MPI_DEBUG=5

# ---- Libraries rebuilt with the Intel toolchain (NOT the old libs32_g, built with gfortran) ----
export MHDG_LIB_DIR=/home/mcapasso/Documents/workspace/libs32_i_claude
export MHDG_HDF5_DIR=$MHDG_LIB_DIR/hdf5-1.14.6_install
export MHDG_SCOTCH_DIR=$MHDG_LIB_DIR/scotch-v7.0.7_install   # only needed for PASTIX; PETSc downloads its own
export MHDG_GMSH_DIR=/home/mcapasso/Documents/workspace/libs32_g/gmsh-4.11.1-Linux64-sdk  # prebuilt SDK, C API

export PETSC_ARCH=arch-opt
export MHDG_PETSC_DIR=$MHDG_LIB_DIR/petsc-3.18.6_intel_install

export LD_LIBRARY_PATH=$MHDG_HDF5_DIR/lib:$MHDG_PETSC_DIR/lib:$MHDG_GMSH_DIR/lib:$LD_LIBRARY_PATH
export PKG_CONFIG_PATH=$MHDG_PETSC_DIR/lib/pkgconfig:$PKG_CONFIG_PATH

echo "Compiler: $(which mpiifx)"
echo "MKL: $MKLROOT"
echo "HDF5: $MHDG_HDF5_DIR"
echo "PETSC: $MHDG_PETSC_DIR"
echo "GMSH: $MHDG_GMSH_DIR"

# Pitagora (CINECA): GNU + OpenMPI + PETSc 3.22 modules (see test/modules.sh); selects Make.inc/arch.make_pitagora
export MHDG_ARCH=arch.make_pitagora

# HWLOC main directory ($HWLOC_DIR for mesocentre, $HWLOC_HOME for marconi)
export MHDG_HWLOC_DIR=/usr

# Set where the libraries are (if common directory)
export MHDG_LIB_DIR=/pitagora/home/userexternal/mcapasso/workspace/libs32_g

# HDF5 main directory ($HDF5_DIR for mesocentre, $HDF5_HOME for marconi)
export MHDG_HDF5_DIR=$HDF5_HOME
#export MHDG_HDF5_DIR=$MHDG_LIB_DIR/hdf5-1.14.6_parallel_install
export MHDG_OPENBLAS_DIR=$OPENBLAS_HOME
export MHDG_PETSC_DIR=$PETSC_HOME
# METIS (domain decomposition split_mesh_metis): spack module loaded with petsc
export MHDG_METIS_DIR=$METIS_HOME
export PETSC_ARCH=arch-linux-c-opt
#export MHDG_PETSC_DIR=/pitagora/home/userexternal/rduell00/libs/petsc-3.20.6
#export MHDG_MKL_DIR=$MKLROOT
#export MHDG_MKL_DIR=/pitagora/prod/spack/6.1/install/0.22/linux-rhel9-zen4/gcc-11.4.1/intel-oneapi-mkl-2024.0.0-jpu623bupxoyrxieplsyrg4riuaugpbd/mkl/2024.0

# Set where the PETSC are (if common directory)

# Set the libraries (uncomment or add what you need)
#export MHDG_PASTIX_DIR=$MHDG_LIB_DIR/pastix-v6.4.0_install
#source $MHDG_PASTIX_DIR/bin/pastix_env.sh
#source $MHDG_PASTIX_DIR/bin/spm_env.sh
#export MHDG_SCOTCH_DIR=$MHDG_LIB_DIR/scotch-v7.0.7_install
#export MHDG_GMSH_DIR=$MHDG_LIB_DIR/gmsh-4.11.1-Linux64-sdk
export MHDG_GMSH_DIR=$MHDG_LIB_DIR/gmsh-4.14.0_install
#export MHDG_PETSC_DIR=$MHDG_LIB_DIR/petsc-3.18.0_install
#export MHDG_PSBLAS_DIR=$MHDG_LIB_DIR/psblas3
#export MHDG_MLD2P4_DIR=$MHDG_LIB_DIR/mld2p4-2

echo "$MHDG_HWLOC_DIR"
echo "$MHDG_LIB_DIR"
echo "$MHDG_HDF5_DIR"
echo "$MHDG_PETSC_DIR"
echo "$MHDG_MKL_DIR"
echo "$MHDG_PASTIX_DIR"
echo "$MHDG_SCOTCH_DIR"
echo "$MHDG_GMSH_DIR"
echo "$MHDG_HDF5_DIR"

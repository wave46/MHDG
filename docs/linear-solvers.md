# Installing a linear solver on Linux

Choose **PaStiX** for the [first circular plasma](../README.md#first-checkpoint-and-plot)
or **PETSc with MUMPS** for the [diverted plasma](../examples/diverted/README.md)
and [IMAS](simulation/demo-data.md#run-a-short-imas-example) settings.
You can install both under different prefixes.

These examples use GNU Fortran, Open MPI, LP64 BLAS/LAPACK and the
[system packages](installation.md#dependencies) from the build guide.
Start in an empty working directory. Use a new installation prefix if
you already have a working copy. Reduce the number of build jobs on
a small machine.

```bash
sudo apt-get install cmake flex bison python3 wget
mkdir -p "$HOME/libs"
mpifort -show
mpirun --version
```

## PaStiX with SCOTCH

Build [SCOTCH](https://gitlab.inria.fr/scotch/scotch) first. Enable
PT-SCOTCH and use 32-bit indices for both libraries. These settings
support both serial and MPI runs.

```bash
wget https://gitlab.inria.fr/scotch/scotch/-/archive/v7.0.10/scotch-v7.0.10.tar.gz
tar -xzf scotch-v7.0.10.tar.gz
export SCOTCH_DIR="$HOME/libs/scotch_32"
cmake -S scotch-v7.0.10 -B scotch-build \
  -DCMAKE_INSTALL_PREFIX="$SCOTCH_DIR" -DCMAKE_BUILD_TYPE=Release \
  -DINTSIZE=32 -DBUILD_SHARED_LIBS=ON -DBUILD_PTSCOTCH=ON
cmake --build scotch-build -j6
cmake --install scotch-build
```

In the same shell, build [PaStiX](https://solverstack.gitlabpages.inria.fr/pastix/md_docs_2doxygen_2chapters_2Pastix__Install.html)
with its Fortran interface. Use the release archive, which includes
the build modules.

```bash
wget https://files.inria.fr/pastix/releases/v6/pastix-6.4.0.tar.gz
tar -xzf pastix-6.4.0.tar.gz
export LD_LIBRARY_PATH="$SCOTCH_DIR/lib${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"
cmake -S pastix-6.4.0 -B pastix-build \
  -DCMAKE_INSTALL_PREFIX="$HOME/libs/pastix_32" -DCMAKE_BUILD_TYPE=Release \
  -DPASTIX_INT64=OFF -DPASTIX_WITH_MPI=ON -DPASTIX_WITH_FORTRAN=ON \
  -DBUILD_SHARED_LIBS=ON -DSCOTCH_DIR="$SCOTCH_DIR"
cmake --build pastix-build -j6
cmake --install pastix-build
```

Install [Gmsh](installation.md#gmsh), then
[build SolEdge-HDG](installation.md#serial-pastix).

## PETSc with MUMPS

The [PETSc installer](https://petsc.org/release/install/install/) can
download and build MUMPS, ScaLAPACK and METIS with the same MPI wrappers.
Start in a fresh shell with `PETSC_DIR` and `PETSC_ARCH` unset.

```bash
wget https://web.cels.anl.gov/projects/petsc/download/release-snapshots/petsc-3.26.0.tar.gz
tar -xzf petsc-3.26.0.tar.gz
cd petsc-3.26.0
./configure --prefix="$HOME/libs/petsc" \
  --with-cc=mpicc --with-cxx=mpicxx --with-fc=mpifort --with-debugging=0 \
  --download-mumps --download-scalapack --download-metis --with-make-np=6
make -j6 all
make install
make PETSC_DIR="$HOME/libs/petsc" PETSC_ARCH="" check
```

Check that the MPI, MUMPS and Fortran examples pass. If the only
difference in the test output is `No protocol specified` on a headless
machine with Open MPI, retry with hwloc's graphics probe disabled for
this command.

```bash
HWLOC_COMPONENTS=-gl make PETSC_DIR="$HOME/libs/petsc" PETSC_ARCH="" check
```

Install [Gmsh](installation.md#gmsh), then follow the
[MPI build with PETSc](installation.md#mpi-with-petsc).

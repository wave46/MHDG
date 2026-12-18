# Building SolEdge-HDG

For a first 2D calculation, the local PaStiX build runs on one process.
For a larger mesh, the MPI build divides the poloidal domain between ranks.
Both builds can use OpenMP threads. On [Pitagora DCGP](#pitagora-dcgp),
use the site environment instead of the local setup.

## Dependencies

The default build uses GNU Fortran and an MPI wrapper, BLAS/LAPACK,
HDF5 with Fortran support, Gmsh and SCOTCH/PaStiX. PETSc is
also supported. On Debian, begin with the system packages below.

```bash
sudo apt-get install make pkg-config gfortran openmpi-bin libopenmpi-dev \
  libblas-dev liblapack-dev liblapacke-dev libhdf5-dev libhwloc-dev zlib1g-dev \
  libxt-dev libglu1-mesa libxcursor1 libxft2 libxinerama1 libxext6
```

Use LP64 BLAS/LAPACK and choose one linear solver.

- For [PaStiX](https://solverstack.gitlabpages.inria.fr/pastix/), install
  [SCOTCH](https://gitlab.inria.fr/scotch/scotch) with PT-SCOTCH, even for
  the serial build. Use 32-bit indices and enable PaStiX Fortran bindings.
- For [PETSc](https://petsc.org/release/install/install/), use real double
  precision, 32-bit indices and Fortran bindings. PETSc 3.26.0 with MUMPS
  has been tested. Older builds need the Fortran binding of
  `MatGetFactorAvailable`.

### Gmsh

Install Gmsh before building SolEdge-HDG. Versions 4.11.1 and 4.14.1
have been tested. The simplest option on Linux x86-64 is to download
the [Gmsh SDK](https://gmsh.info/bin/Linux/). From the download directory,
unpack the SDK and set its location before sourcing the solver environment.

```bash
mkdir -p "$HOME/libs"
tar -xzf gmsh-4.14.1-Linux64-sdk.tgz -C "$HOME/libs"
export MHDG_GMSH_DIR="$HOME/libs/gmsh-4.14.1-Linux64-sdk"
```

SolEdge-HDG needs both `include/gmsh.f90` and `lib/libgmsh.so` (or
`lib64/libgmsh.so`) under the same prefix. The command-line executable
alone is insufficient.

#### Building Gmsh from source

For Gmsh 4.11.1, start in a writable copy of the source directory.
CMake writes a version file under `doc/texinfo/` during configuration.
The example below uses CMake 4 and a C++ compiler. The policy option
allows CMake 4 to configure this older release. Keep the mesh and BAMG
modules enabled for aligned mesh adaptation.

```bash
export MHDG_GMSH_DIR="$HOME/libs/gmsh-4.11.1"
cmake -S . -B build-hdg -DCMAKE_POLICY_VERSION_MINIMUM=3.5 \
  -DENABLE_BUILD_SHARED=ON -DENABLE_BAMG=ON \
  -DCMAKE_INSTALL_PREFIX="$MHDG_GMSH_DIR" -DCMAKE_INSTALL_LIBDIR=lib
cmake --build build-hdg --target shared --parallel 4
cmake --install build-hdg
```

## Local builds

Start in `lib/` in a fresh Bash shell. Set `MHDG_GMSH_DIR` as shown
[above](#gmsh). The [build settings](../lib/Make.inc/arch.make) use
`mpifort` with GNU Fortran flags. Check that `mpifort -show` selects
GNU Fortran and that `mpirun --version` reports the same MPI implementation
as the compiler wrapper. Use compatible Fortran modules for MPI, HDF5
and your linear solver.

### Serial PaStiX

The [local initializer](../lib/Make.inc/init_vars_libs.sh)
looks under `$HOME/libs` for `pastix_32`, `scotch_32` and
`gmsh-4.11.1-Linux64-sdk`. Export `MHDG_LIB_DIR` to change the parent,
or set `MHDG_PASTIX_DIR`, `MHDG_SCOTCH_DIR` and `MHDG_GMSH_DIR` individually
before sourcing. If SCOTCH is outside the system library search path,
include its `lib/` directory in `LD_LIBRARY_PATH`. The default executable
is `test/MHDG-NGammaTiTeNeutral-serial-2D`.

```bash
source Make.inc/init_vars_libs.sh && make -j
```

### MPI with PETSc

Export the solver choices before sourcing the local initializer so it
skips PaStiX. Set `PETSC_DIR` to your installation prefix.
For an in-tree PETSc build, also export its `PETSC_ARCH`. If modules already
expose PETSc through `pkg-config` and the runtime library path, the prefix
can be omitted.

```bash
export MODE=parall PASTIX=no PETSC=yes
export PETSC_DIR=/path/to/petsc
source Make.inc/init_vars_libs.sh && pkg-config --modversion PETSc && make -j
```

### MPI with PaStiX

With an MPI-enabled PaStiX installation, use the same local setup as
for serial PaStiX. In a clean build directory, run

```bash
export MODE=parall PASTIX=yes PETSC=no
source Make.inc/init_vars_libs.sh && make -j
```

If METIS is installed separately, set `METIS_DIR` to its prefix before
building. Without a usable METIS library the default build selects
geometric partitioning. Both choices are described in the
[partitioning guide](simulation/configuration.md#mpi-mesh-partitioning).

## Pitagora DCGP

First [install Gmsh](#gmsh) on Pitagora. The
[site initializer](../lib/Make.inc/init_vars_libs_pitagora.sh) looks in
`$HOME/libs/gmsh-4.14.1` by default. If you unpacked the SDK as above,
export `MHDG_GMSH_DIR` as shown there before sourcing the initializer.
From `lib/`, load the site modules and build with MPI and PETSc.

```bash
source Make.inc/init_vars_libs_pitagora.sh && make -j
```

Use the same Gmsh path and source the same initializer in the batch job.

## Rebuilding after a change

Use `make clean` before switching model, dimension, serial/MPI mode,
compiler, build type, Gmsh version or solver backend in an existing build directory.
For the same configuration, repeat `make -j`. Explicit Make arguments
override environment settings. The build copies the executable to `test/`.
For a new shell or batch job, source the same environment before launching
the solver. The [startup guide](simulation/configuration.md#obtain-an-initial-plasma-and-reduce-diffusion)
describes the first run.

## Running with MPI

Set `HDG_SOLVER` to the absolute path of
`test/MHDG-NGammaTiTeNeutral-parall-2D` in your solver checkout. In the
[case directory](simulation/configuration.md#prepare-geometry-and-physical-inputs),
create `res/` and use the launcher for your MPI installation. If
`mpirun` selects a different MPI implementation, replace it in the commands
below with the matching launcher, for example `mpirun.openmpi` on Debian.
For a first run on two cores, use one thread per rank.

```bash
mkdir -p res
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
mpirun -np 2 "$HDG_SOLVER" mesh.msh
```

For a larger case, this Open MPI example uses 12 physical cores across
two sockets. It places two ranks on each socket and gives each rank three
cores for its three OpenMP threads. Check the available cores with `lscpu`.

```bash
export OMP_NUM_THREADS=3 OMP_PLACES=cores OMP_PROC_BIND=close OMP_DYNAMIC=false
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
mpirun --map-by ppr:2:socket:PE=3 --bind-to core -np 4 "$HDG_SOLVER" mesh.msh
```

Match `PE` to `OMP_NUM_THREADS`. Add `--report-bindings` to check the placement.

For a restart, append the [saved solution path](simulation/restart-and-output.md#starting-from-a-saved-solution)
after the mesh argument. On a cluster, use the site's launcher and CPU binding
for the resources allocated to your job.

## Troubleshooting

| Symptom | Check |
| --- | --- |
| Missing Fortran modules or libraries | Run `pkg-config --modversion` with `pastix pastixf` or `PETSc`. Check `hdf5_fortran` or Debian's `hdf5` and the HDF5 Fortran development package. |
| BLAS or LAPACK mismatch | Use LP64. The build prefers OpenBLAS. Export `MHDG_BLAS_PACKAGES='blas lapack'` to select separate packages. |
| Gmsh build or link failure | Check the [Fortran interface and shared library](#gmsh) under the same prefix. |
| MPI reports geometric partitioning | Set `METIS_DIR` to a prefix with a matching header and library. Use `make -j METIS=yes` to require METIS. See [MPI partitioning](simulation/configuration.md#mpi-mesh-partitioning). |
| PETSc executable requests PaStiX | Check the selected executable and [`sollib`](simulation/configuration.md#linear-solver-selection) in `param.txt`. |

## Reproducing older calculations

Current builds include the standard triangular Fekete nodes. If an older
executable requires a node table, export it from the solver root with
`python3 tools/export_fekete_nodes.py /path/to/positionFeketeNodesTri2D.h5`.
A table with that name in the run directory also overrides the embedded nodes
in current builds, for example when reproducing a run that used custom nodes.

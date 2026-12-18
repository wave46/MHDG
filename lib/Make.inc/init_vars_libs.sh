#!/bin/bash
# Source from lib/ before building and running locally. Set overrides first.
# Pitagora uses its own module environment in init_vars_libs_pitagora.sh.

export MHDG_HWLOC_DIR="${MHDG_HWLOC_DIR:-/usr/lib}"
export MHDG_HDF5_DIR="${MHDG_HDF5_DIR:-/usr/lib}"
export MHDG_LIB_DIR="${MHDG_LIB_DIR:-$HOME/libs}"
export MHDG_GMSH_DIR="${MHDG_GMSH_DIR:-$MHDG_LIB_DIR/gmsh-4.11.1-Linux64-sdk}"

# Match arch.make defaults. A PETSc-only installation can skip pastix_env.
if [[ ${PASTIX:-yes} == yes ]]; then
    export MHDG_SCOTCH_DIR="${MHDG_SCOTCH_DIR:-$MHDG_LIB_DIR/scotch_32}"
    export MHDG_PASTIX_DIR="${MHDG_PASTIX_DIR:-$MHDG_LIB_DIR/pastix_32}"
    if [[ -r "$MHDG_PASTIX_DIR/bin/pastix_env" ]]; then
        source "$MHDG_PASTIX_DIR/bin/pastix_env" || return 1
    elif ! "${PKG_CONFIG:-pkg-config}" --exists pastix pastixf; then
        echo "PaStiX unavailable. Set MHDG_PASTIX_DIR or export PASTIX=no PETSC=yes before sourcing." >&2
        return 1
    fi
    echo "SCOTCH directory: $MHDG_SCOTCH_DIR"
    echo "PaStiX metadata: $("${PKG_CONFIG:-pkg-config}" --variable=prefix pastix)"
fi

# PETSc puts its metadata under the installation prefix or the build tree.
if [[ ${PETSC:-no} == yes && -n ${PETSC_DIR:-} ]]; then
    mhdg_petsc_lib="$PETSC_DIR${PETSC_ARCH:+/$PETSC_ARCH}/lib"
    export PKG_CONFIG_PATH="$mhdg_petsc_lib/pkgconfig${PKG_CONFIG_PATH:+:$PKG_CONFIG_PATH}"
    export LD_LIBRARY_PATH="$mhdg_petsc_lib${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"
    unset mhdg_petsc_lib
fi

echo "Gmsh directory: $MHDG_GMSH_DIR"

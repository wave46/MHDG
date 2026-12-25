#!/bin/bash
# Source from lib/ before building and running locally. Set overrides first.
# Pitagora uses its own module environment in init_vars_libs_pitagora.sh.

export MHDG_HWLOC_DIR="${MHDG_HWLOC_DIR:-/usr/lib}"
export MHDG_HDF5_DIR="${MHDG_HDF5_DIR:-/usr/lib}"
export MHDG_LIB_DIR="${MHDG_LIB_DIR:-$HOME/libs}"

# Add an existing directory once, even when this file is sourced repeatedly.
_mhdg_prepend_path() {
    local variable=$1 directory=$2
    local current=${!variable-}
    [[ -d "$directory" ]] || return 0
    [[ ":$current:" == *":$directory:"* ]] && return 0
    export "$variable=$directory${current:+:$current}"
}

_mhdg_use_libdir() {
    _mhdg_prepend_path PKG_CONFIG_PATH "$1/pkgconfig"
    _mhdg_prepend_path LD_LIBRARY_PATH "$1"
}

# Gmsh needs the Fortran interface and shared library from the same installation.
# Prefer the original SDK when both tested versions are installed.
if [[ -z ${MHDG_GMSH_DIR:-} ]]; then
    for mhdg_gmsh in "$MHDG_LIB_DIR"/{gmsh-4.11.1-Linux64-sdk,gmsh-4.14.1-Linux64-sdk,gmsh-4.11.1}; do
        [[ -f "$mhdg_gmsh/include/gmsh.f90" ]] || continue
        if [[ -f "$mhdg_gmsh/lib/libgmsh.so" || -f "$mhdg_gmsh/lib64/libgmsh.so" ]]; then
            MHDG_GMSH_DIR="$mhdg_gmsh"
            break
        fi
    done
    unset mhdg_gmsh
fi
export MHDG_GMSH_DIR="${MHDG_GMSH_DIR:-$MHDG_LIB_DIR/gmsh-4.11.1-Linux64-sdk}"

# PaStiX and SCOTCH are enabled by default, as in arch.make.
if [[ ${PASTIX:-yes} == yes ]]; then
    export MHDG_SCOTCH_DIR="${MHDG_SCOTCH_DIR:-$MHDG_LIB_DIR/scotch_32}"
    export MHDG_PASTIX_DIR="${MHDG_PASTIX_DIR:-$MHDG_LIB_DIR/pastix_32}"

    # Prefer pkg-config metadata. Older installations may need pastix_env.
    if [[ -r "$MHDG_PASTIX_DIR/lib/pkgconfig/pastix.pc" ]]; then
        _mhdg_use_libdir "$MHDG_PASTIX_DIR/lib"
    elif [[ -r "$MHDG_PASTIX_DIR/lib64/pkgconfig/pastix.pc" ]]; then
        _mhdg_use_libdir "$MHDG_PASTIX_DIR/lib64"
    elif [[ -r "$MHDG_PASTIX_DIR/bin/pastix_env" ]]; then
        source "$MHDG_PASTIX_DIR/bin/pastix_env" || {
            unset -f _mhdg_prepend_path _mhdg_use_libdir
            return 1
        }
    fi
    _mhdg_prepend_path LD_LIBRARY_PATH "$MHDG_SCOTCH_DIR/lib"

    if ! "${PKG_CONFIG:-pkg-config}" --exists pastix pastixf; then
        echo "PaStiX unavailable. Set MHDG_PASTIX_DIR or export PASTIX=no PETSC=yes before sourcing." >&2
        unset -f _mhdg_prepend_path _mhdg_use_libdir
        return 1
    fi
    echo "SCOTCH directory: $MHDG_SCOTCH_DIR"
    echo "PaStiX metadata: $("${PKG_CONFIG:-pkg-config}" --variable=prefix pastix)"
fi

# PETSc can come from an explicit prefix, a loaded environment or a local install.
if [[ ${PETSC:-no} == yes ]]; then
    if [[ -z ${PETSC_DIR:-} && -z ${PETSC_ARCH:-} && -f "$MHDG_LIB_DIR/petsc/lib/pkgconfig/PETSc.pc" ]] &&
       ! "${PKG_CONFIG:-pkg-config}" --exists PETSc; then
        export PETSC_DIR="$MHDG_LIB_DIR/petsc"
    fi

    if [[ -n ${PETSC_DIR:-} ]]; then
        # An in-tree build stores its libraries under PETSC_ARCH.
        _mhdg_use_libdir "$PETSC_DIR${PETSC_ARCH:+/$PETSC_ARCH}/lib"
    fi
fi

unset -f _mhdg_prepend_path _mhdg_use_libdir
echo "Gmsh directory: $MHDG_GMSH_DIR"

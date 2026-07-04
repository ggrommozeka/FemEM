#!/usr/bin/env bash
# install_petsc.sh — Build and install PETSc.
set -euo pipefail

if [ -z "${SUDO:-}" ]; then
    SUDO=""
    if [ "$(id -u)" -ne 0 ]; then
        SUDO="sudo"
    fi
fi

SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
SOURCES_DIR="$SCRIPT_DIR/sources"

PREFIX="${PREFIX:-/opt/petsc}"
OPENMPI_PREFIX="${OPENMPI_PREFIX:-/opt/openmpi}"
OPENBLAS_PREFIX="${OPENBLAS_PREFIX:-/opt/openblas}"
SCALAPACK_PREFIX="${SCALAPACK_PREFIX:-/opt/scalapack}"
HYPRE_PREFIX="${HYPRE_PREFIX:-/opt/hypre}"
MUMPS_PREFIX="${MUMPS_PREFIX:-/opt/mumps}"
METIS_PREFIX="${METIS_PREFIX:-/opt/metis}"
GKLIB_PREFIX="${GKLIB_PREFIX:-/opt/gklib}"
PARMETIS_PREFIX="${PARMETIS_PREFIX:-/opt/parmetis}"

for arg in "$@"; do
    case "$arg" in
        --prefix=*) PREFIX="${arg#--prefix=}" ;;
        --openmpi-prefix=*) OPENMPI_PREFIX="${arg#--openmpi-prefix=}" ;;
        --openblas-prefix=*) OPENBLAS_PREFIX="${arg#--openblas-prefix=}" ;;
        --scalapack-prefix=*) SCALAPACK_PREFIX="${arg#--scalapack-prefix=}" ;;
        --hypre-prefix=*) HYPRE_PREFIX="${arg#--hypre-prefix=}" ;;
        --mumps-prefix=*) MUMPS_PREFIX="${arg#--mumps-prefix=}" ;;
        --metis-prefix=*) METIS_PREFIX="${arg#--metis-prefix=}" ;;
        --gklib-prefix=*) GKLIB_PREFIX="${arg#--gklib-prefix=}" ;;
        --parmetis-prefix=*) PARMETIS_PREFIX="${arg#--parmetis-prefix=}" ;;
    esac
done

SRC_DIR="$SOURCES_DIR/petsc-3.24.5"

if [ ! -d "$SRC_DIR" ]; then
    echo "Error: source directory not found: $SRC_DIR" >&2
    echo "Run download.sh first." >&2
    exit 1
fi

if [ -d "$PREFIX" ]; then
    echo "Removing existing installation: $PREFIX"
    $SUDO rm -rf "$PREFIX"
fi

cd "$SRC_DIR"

./configure \
    --prefix="$PREFIX" \
    --with-cc="$OPENMPI_PREFIX/bin/mpicc" \
    --with-cxx="$OPENMPI_PREFIX/bin/mpicxx" \
    --with-fc="$OPENMPI_PREFIX/bin/mpifort" \
    --with-blaslapack-dir="$OPENBLAS_PREFIX" \
    --with-scalapack-dir="$SCALAPACK_PREFIX" \
    --with-hypre-dir="$HYPRE_PREFIX" \
    --with-mumps-dir="$MUMPS_PREFIX" \
    --with-metis=1 \
    --with-metis-include="$METIS_PREFIX/include" \
    --with-metis-lib="-L$METIS_PREFIX/lib -L$GKLIB_PREFIX/lib -lmetis -lGKlib" \
    --with-parmetis=1 \
    --with-parmetis-include="$PARMETIS_PREFIX/include" \
    --with-parmetis-lib="-L$PARMETIS_PREFIX/lib -L$METIS_PREFIX/lib -lparmetis -lmetis -lGKlib" \
    --with-mpi=1 \
    --with-shared-libraries=1 \
    --with-debugging=0 \
    --download-fblaslapack=0 \
    COPTFLAGS="-O3 -march=native" \
    CXXOPTFLAGS="-O3 -march=native" \
    FOPTFLAGS="-O3 -march=native"

make all -j"$(nproc)"
$SUDO make install

echo ""
echo "PETSc installed to: $PREFIX"

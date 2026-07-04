#!/usr/bin/env bash
# install_mumps.sh — Build and install MUMPS.
set -euo pipefail

if [ -z "${SUDO:-}" ]; then
    SUDO=""
    if [ "$(id -u)" -ne 0 ]; then
        SUDO="sudo"
    fi
fi

SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
SOURCES_DIR="$SCRIPT_DIR/sources"

PREFIX="${PREFIX:-/opt/mumps}"
OPENMPI_PREFIX="${OPENMPI_PREFIX:-/opt/openmpi}"
OPENBLAS_PREFIX="${OPENBLAS_PREFIX:-/opt/openblas}"
SCALAPACK_PREFIX="${SCALAPACK_PREFIX:-/opt/scalapack}"

for arg in "$@"; do
    case "$arg" in
        --prefix=*) PREFIX="${arg#--prefix=}" ;;
        --openmpi-prefix=*) OPENMPI_PREFIX="${arg#--openmpi-prefix=}" ;;
        --openblas-prefix=*) OPENBLAS_PREFIX="${arg#--openblas-prefix=}" ;;
        --scalapack-prefix=*) SCALAPACK_PREFIX="${arg#--scalapack-prefix=}" ;;
    esac
done

SRC_DIR="$SOURCES_DIR/mumps-superbuild"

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
mkdir -p build && cd build

cmake .. \
    -DCMAKE_INSTALL_PREFIX="$PREFIX" \
    -DCMAKE_BUILD_TYPE=Release \
    -DBUILD_SHARED_LIBS=ON \
    -DMUMPS_parallel=ON \
    -DCMAKE_C_COMPILER="$OPENMPI_PREFIX/bin/mpicc" \
    -DCMAKE_CXX_COMPILER="$OPENMPI_PREFIX/bin/mpicxx" \
    -DCMAKE_Fortran_COMPILER="$OPENMPI_PREFIX/bin/mpif90" \
    -DLAPACK_VENDOR=OpenBLAS \
    -DCMAKE_PREFIX_PATH="$OPENBLAS_PREFIX" \
    -DSCALAPACK_ROOT="$SCALAPACK_PREFIX" \
    -DCMAKE_VERBOSE_MAKEFILE=ON \
    -DBUILD_SINGLE=ON \
    -DBUILD_DOUBLE=ON \
    -DBUILD_COMPLEX=ON \
    -DBUILD_COMPLEX16=ON

cmake --build . -j"$(nproc)"
$SUDO cmake --install .

echo ""
echo "MUMPS installed to: $PREFIX"

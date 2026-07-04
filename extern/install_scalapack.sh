#!/usr/bin/env bash
# install_scalapack.sh — Build and install ScaLAPACK.
set -euo pipefail

if [ -z "${SUDO:-}" ]; then
    SUDO=""
    if [ "$(id -u)" -ne 0 ]; then
        SUDO="sudo"
    fi
fi

SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
SOURCES_DIR="$SCRIPT_DIR/sources"

PREFIX="${PREFIX:-/opt/scalapack}"
OPENMPI_PREFIX="${OPENMPI_PREFIX:-/opt/openmpi}"
OPENBLAS_PREFIX="${OPENBLAS_PREFIX:-/opt/openblas}"

for arg in "$@"; do
    case "$arg" in
        --prefix=*) PREFIX="${arg#--prefix=}" ;;
        --openmpi-prefix=*) OPENMPI_PREFIX="${arg#--openmpi-prefix=}" ;;
        --openblas-prefix=*) OPENBLAS_PREFIX="${arg#--openblas-prefix=}" ;;
    esac
done

SRC_DIR="$SOURCES_DIR/scalapack-2.2.2"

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
    -DCMAKE_PREFIX_PATH="$OPENMPI_PREFIX;$OPENBLAS_PREFIX" \
    -DCMAKE_C_COMPILER="$OPENMPI_PREFIX/bin/mpicc" \
    -DCMAKE_CXX_COMPILER="$OPENMPI_PREFIX/bin/mpicxx" \
    -DCMAKE_Fortran_COMPILER="$OPENMPI_PREFIX/bin/mpifort" \
    -DBLAS_LIBRARIES="$OPENBLAS_PREFIX/lib/libopenblas.so" \
    -DLAPACK_LIBRARIES="$OPENBLAS_PREFIX/lib/libopenblas.so" \
    -DCMAKE_C_FLAGS="-fpermissive" \
    -DCMAKE_Fortran_FLAGS="-fallow-argument-mismatch" \
    -DBUILD_SHARED_LIBS=ON \
    -DCMAKE_POSITION_INDEPENDENT_CODE=ON \
    -DCMAKE_VERBOSE_MAKEFILE=ON

$SUDO make install -j"$(nproc)"

echo ""
echo "ScaLAPACK installed to: $PREFIX"

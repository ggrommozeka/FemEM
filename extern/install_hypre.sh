#!/usr/bin/env bash
# install_hypre.sh — Build and install Hypre.
set -euo pipefail

if [ -z "${SUDO:-}" ]; then
    SUDO=""
    if [ "$(id -u)" -ne 0 ]; then
        SUDO="sudo"
    fi
fi

SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
SOURCES_DIR="$SCRIPT_DIR/sources"

PREFIX="${PREFIX:-/opt/hypre}"
OPENMPI_PREFIX="${OPENMPI_PREFIX:-/opt/openmpi}"

for arg in "$@"; do
    case "$arg" in
        --prefix=*) PREFIX="${arg#--prefix=}" ;;
        --openmpi-prefix=*) OPENMPI_PREFIX="${arg#--openmpi-prefix=}" ;;
    esac
done

SRC_DIR="$SOURCES_DIR/hypre-3.1.0"

if [ ! -d "$SRC_DIR" ]; then
    echo "Error: source directory not found: $SRC_DIR" >&2
    echo "Run download.sh first." >&2
    exit 1
fi

if [ -d "$PREFIX" ]; then
    echo "Removing existing installation: $PREFIX"
    $SUDO rm -rf "$PREFIX"
fi

cd "$SRC_DIR/src"

CC="$OPENMPI_PREFIX/bin/mpicc" \
CXX="$OPENMPI_PREFIX/bin/mpicxx" \
F77="$OPENMPI_PREFIX/bin/mpif90" \
./configure \
    --disable-fortran \
    --prefix="$PREFIX" \
    --enable-shared

$SUDO make install -j"$(nproc)"

echo ""
echo "Hypre installed to: $PREFIX"

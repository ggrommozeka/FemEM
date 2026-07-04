#!/usr/bin/env bash
# install_openblas.sh — Build and install OpenBLAS.
set -euo pipefail

if [ -z "${SUDO:-}" ]; then
    SUDO=""
    if [ "$(id -u)" -ne 0 ]; then
        SUDO="sudo"
    fi
fi

SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
SOURCES_DIR="$SCRIPT_DIR/sources"

PREFIX="${PREFIX:-/opt/openblas}"

for arg in "$@"; do
    case "$arg" in
        --prefix=*) PREFIX="${arg#--prefix=}" ;;
    esac
done

SRC_DIR="$SOURCES_DIR/OpenBLAS-0.3.31"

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

make -j"$(nproc)" PREFIX="$PREFIX" USE_OPENMP=0 CC=/usr/bin/gcc FC=/usr/bin/gfortran
$SUDO make install PREFIX="$PREFIX"
$SUDO cp "$PREFIX/lib/libopenblas.a" "$PREFIX/lib/libblas.a"

echo ""
echo "OpenBLAS installed to: $PREFIX"

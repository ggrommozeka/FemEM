#!/usr/bin/env bash
# install_openmpi.sh — Build and install OpenMPI.
set -euo pipefail

if [ -z "${SUDO:-}" ]; then
    SUDO=""
    if [ "$(id -u)" -ne 0 ]; then
        SUDO="sudo"
    fi
fi

SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
SOURCES_DIR="$SCRIPT_DIR/sources"

PREFIX="${PREFIX:-/opt/openmpi}"

for arg in "$@"; do
    case "$arg" in
        --prefix=*) PREFIX="${arg#--prefix=}" ;;
    esac
done

SRC_DIR="$SOURCES_DIR/openmpi-5.0.10"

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

../configure --prefix="$PREFIX" CC=/usr/bin/gcc CXX=/usr/bin/g++ FC=/usr/bin/gfortran 

$SUDO make all install -j"$(nproc)"

echo ""
echo "OpenMPI installed to: $PREFIX"

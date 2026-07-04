#!/usr/bin/env bash
# install_slepc.sh — Build and install SLEPc.
set -euo pipefail

if [ -z "${SUDO:-}" ]; then
    SUDO=""
    if [ "$(id -u)" -ne 0 ]; then
        SUDO="sudo"
    fi
fi

SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
SOURCES_DIR="$SCRIPT_DIR/sources"

PREFIX="${PREFIX:-/opt/slepc}"
PETSC_PREFIX="${PETSC_PREFIX:-/opt/petsc}"

for arg in "$@"; do
    case "$arg" in
        --prefix=*) PREFIX="${arg#--prefix=}" ;;
        --petsc-prefix=*) PETSC_PREFIX="${arg#--petsc-prefix=}" ;;
    esac
done

SRC_DIR="$SOURCES_DIR/slepc-3.24.3"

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

export PETSC_DIR="$PETSC_PREFIX"

./configure --prefix="$PREFIX"
make all -j"$(nproc)"
$SUDO make install SLEPC_DIR="$PWD" PETSC_DIR="$PETSC_PREFIX"

echo ""
echo "SLEPc installed to: $PREFIX"

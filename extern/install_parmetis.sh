#!/usr/bin/env bash
# install_parmetis.sh — Build and install ParMETIS.
set -euo pipefail

if [ -z "${SUDO:-}" ]; then
    SUDO=""
    if [ "$(id -u)" -ne 0 ]; then
        SUDO="sudo"
    fi
fi

SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
SOURCES_DIR="$SCRIPT_DIR/sources"

PREFIX="${PREFIX:-/opt/parmetis}"
METIS_PREFIX="${METIS_PREFIX:-/opt/metis}"
OPENMPI_PREFIX="${OPENMPI_PREFIX:-/opt/openmpi}"
GKLIB_PREFIX="${GKLIB_PREFIX:-/opt/gklib}"

for arg in "$@"; do
    case "$arg" in
        --prefix=*) PREFIX="${arg#--prefix=}" ;;
        --metis-prefix=*) METIS_PREFIX="${arg#--metis-prefix=}" ;;
        --openmpi-prefix=*) OPENMPI_PREFIX="${arg#--openmpi-prefix=}" ;;
        --gklib-prefix=*) GKLIB_PREFIX="${arg#--gklib-prefix=}" ;;
    esac
done

SRC_DIR="$SOURCES_DIR/ParMETIS"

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

make config \
    cc="$OPENMPI_PREFIX/bin/mpicc" \
    cxx="$OPENMPI_PREFIX/bin/mpicxx" \
    prefix="$PREFIX" \
    gklib_path="$GKLIB_PREFIX" \
    metis_path="$METIS_PREFIX" \
    shared=1

make -j"$(nproc)"
$SUDO make install

echo ""
echo "ParMETIS installed to: $PREFIX"

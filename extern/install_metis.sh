#!/usr/bin/env bash
# install_metis.sh — Build and install METIS.
set -euo pipefail

if [ -z "${SUDO:-}" ]; then
    SUDO=""
    if [ "$(id -u)" -ne 0 ]; then
        SUDO="sudo"
    fi
fi

SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
SOURCES_DIR="$SCRIPT_DIR/sources"

PREFIX="${PREFIX:-/opt/metis}"
GKLIB_PREFIX="${GKLIB_PREFIX:-/opt/gklib}"

for arg in "$@"; do
    case "$arg" in
        --prefix=*) PREFIX="${arg#--prefix=}" ;;
        --gklib-prefix=*) GKLIB_PREFIX="${arg#--gklib-prefix=}" ;;
    esac
done

SRC_DIR="$SOURCES_DIR/METIS-5.2.1"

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

make config prefix="$PREFIX" gklib_path="$GKLIB_PREFIX" shared=1
make -j"$(nproc)"
$SUDO make install

echo ""
echo "METIS installed to: $PREFIX"

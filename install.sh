#!/usr/bin/env bash
# Configure, build, and install FemEM.
#
# The dependency prefix defaults to extern/prefix (the directory
# extern/install.py fills). Pass --prefix when the libraries live elsewhere.
#
#   ./install.sh
#   ./install.sh --prefix "$HOME/femem-deps"
#   ./install.sh --preset msys2
#   ./install.sh --no-build

set -euo pipefail

ROOT="$(cd "$(dirname "$0")" && pwd)"
PREFIX="${ROOT}/extern/prefix"
PRESET="linux"
NO_BUILD=0

while [[ $# -gt 0 ]]; do
    case "$1" in
        --prefix)
            PREFIX="$2"
            shift 2
            ;;
        --prefix=*)
            PREFIX="${1#--prefix=}"
            shift
            ;;
        --preset)
            PRESET="$2"
            shift 2
            ;;
        --preset=*)
            PRESET="${1#--preset=}"
            shift
            ;;
        --no-build)
            NO_BUILD=1
            shift
            ;;
        -h|--help)
            sed -n '2,12p' "$0"
            exit 0
            ;;
        *)
            echo "Unknown argument: $1" >&2
            exit 1
            ;;
    esac
done

PREFIX="$(realpath -m "$PREFIX")"

if [[ "$NO_BUILD" -eq 0 ]]; then
    cmake --preset "$PRESET" -DCMAKE_PREFIX_PATH="$PREFIX${MINGW_PREFIX:+;$MINGW_PREFIX}"
    cmake --build --preset "$PRESET"
fi

cmake --install "${ROOT}/build/${PRESET}"
echo "Installed to ${ROOT}/install"

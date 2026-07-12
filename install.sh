#!/usr/bin/env bash
# install.sh — Build and install unit_test binary and shared libraries.
#
# Usage:
#     ./install.sh              # full build + install
#     ./install.sh --no-build   # install only (skip cmake build)

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
BUILD_DIR="${SCRIPT_DIR}/build"
GTEST_DIR="/opt/googletest/lib/cmake/GTest"

# ────────────────────────────────────────────────
# Parse arguments
# ────────────────────────────────────────────────
NO_BUILD=0
for arg in "$@"; do
    case "$arg" in
        --no-build) NO_BUILD=1 ;;
        -h|--help)
            echo "Usage: $0 [--no-build]"
            echo "  --no-build  Skip cmake build, install only"
            exit 0
            ;;
        *)
            echo "Unknown argument: $arg" >&2
            exit 1
            ;;
    esac
done

# ────────────────────────────────────────────────
# Build
# ────────────────────────────────────────────────
if [ "$NO_BUILD" -eq 0 ]; then
    echo "==> Configuring..."
    cmake -S "$SCRIPT_DIR" -B "$BUILD_DIR" -DGTest_DIR="$GTEST_DIR"

    echo "==> Building..."
    cmake --build "$BUILD_DIR" -j"$(nproc)"
fi

# ────────────────────────────────────────────────
# Install
# ────────────────────────────────────────────────
echo "==> Installing..."
cmake --install "$BUILD_DIR"

echo ""
echo "Done. Run with:"
echo "  ./install/bin/unit_test"

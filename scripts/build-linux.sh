#!/usr/bin/env bash
# Build FemEM on Debian or Ubuntu, from packages through a ready-to-test tree.
#
#   scripts/build-linux.sh
#   ctest --preset linux --output-on-failure
#
# Pass --test to run ctest in this same command. Re-running skips a dependency
# whose stamp still matches extern/manifest.py.

set -euo pipefail

root="$(cd "$(dirname "$0")/.." && pwd)"
cd "$root"

jobs="$(nproc 2>/dev/null || echo 2)"
skip_system=0
skip_deps=0
clean=0
run_tests=0

usage() {
    cat <<EOF
Usage: scripts/build-linux.sh [options]

Install Debian/Ubuntu build packages, build dependencies into extern/prefix,
then configure and build FemEM with the linux preset.

Options:
  --jobs N                 Parallel jobs for dependencies and FemEM (default: nproc)
  --skip-system-packages   Do not run apt-get (no sudo required)
  --skip-deps              Do not run extern/install.py
  --clean                  Delete build/linux before configuring
  --test                   Run ctest --preset linux after the build
  -h, --help               Show this help
EOF
}

while [[ $# -gt 0 ]]; do
    case "$1" in
        -h|--help)
            usage
            exit 0
            ;;
        -j|--jobs)
            [[ $# -ge 2 ]] || { echo "--jobs needs a number" >&2; exit 2; }
            jobs="$2"
            shift 2
            ;;
        --jobs=*)
            jobs="${1#*=}"
            shift
            ;;
        --skip-system-packages)
            skip_system=1
            shift
            ;;
        --skip-deps)
            skip_deps=1
            shift
            ;;
        --clean)
            clean=1
            shift
            ;;
        --test)
            run_tests=1
            shift
            ;;
        *)
            echo "Unknown option: $1" >&2
            usage >&2
            exit 2
            ;;
    esac
done

if ! [[ "$jobs" =~ ^[1-9][0-9]*$ ]]; then
    echo "--jobs needs a positive integer (got: ${jobs})" >&2
    exit 2
fi

if [[ "$clean" -eq 1 ]]; then
    echo "Removing ${root}/build/linux"
    rm -rf "${root}/build/linux"
fi

if [[ "$skip_system" -eq 0 ]]; then
    if [[ ! -f /etc/debian_version ]]; then
        echo "scripts/build-linux.sh installs packages with apt, which this machine does not have." >&2
        echo "Install gcc, g++, gfortran, cmake, ninja, pkg-config, python3, and perl yourself," >&2
        echo "then re-run with --skip-system-packages." >&2
        exit 1
    fi
    packages=(
        build-essential
        ca-certificates
        cmake
        gfortran
        ninja-build
        perl
        pkg-config
        python3
    )
    if [[ "$(id -u)" -eq 0 ]]; then
        apt-get update
        DEBIAN_FRONTEND=noninteractive apt-get install -y --no-install-recommends "${packages[@]}"
    elif command -v sudo >/dev/null 2>&1; then
        sudo apt-get update
        sudo env DEBIAN_FRONTEND=noninteractive apt-get install -y --no-install-recommends "${packages[@]}"
    else
        echo "Installing packages needs root or sudo." >&2
        echo "Re-run as root, install sudo, or pass --skip-system-packages" >&2
        echo "after installing: ${packages[*]}" >&2
        exit 1
    fi
fi

if [[ "$skip_deps" -eq 0 ]]; then
    python3 "${root}/extern/install.py" --prefix "${root}/extern/prefix" --jobs "$jobs"
elif [[ ! -d "${root}/extern/prefix/lib" ]]; then
    echo "extern/prefix has no libraries. Re-run without --skip-deps." >&2
    exit 1
fi

cmake --preset linux
cmake --build --preset linux --parallel "$jobs"

if [[ "$run_tests" -eq 1 ]]; then
    ctest --preset linux --output-on-failure
else
    echo
    echo "FemEM is built. Run the tests with:"
    echo "  ctest --preset linux --output-on-failure"
    echo "or: scripts/build-linux.sh --skip-system-packages --skip-deps --test"
fi

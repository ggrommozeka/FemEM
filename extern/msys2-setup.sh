#!/usr/bin/env bash
# Install MSYS2 packages and build the libraries pacman does not ship in a
# form FemEM can link. Run this from the UCRT64 or MINGW64 shell:
#
#   extern/msys2-setup.sh
#
# Pacman supplies the toolchain, CMake, Ninja, OpenBLAS, METIS, ParMETIS,
# ScaLAPACK, MS-MPI, yaml-cpp, and GoogleTest. HYPRE, MUMPS, real PETSc
# (with MUMPS), SLEPc, and MFEM are built into extern/prefix from the pins
# in manifest.py. See INSTALL.md for what the pacman PETSc and MFEM
# packages do not provide.

set -euo pipefail

if [[ "${MSYSTEM:-}" != "UCRT64" && "${MSYSTEM:-}" != "MINGW64" ]]; then
    echo "Open the MSYS2 UCRT64 or MINGW64 shell first (this is ${MSYSTEM:-not MSYS2})." >&2
    echo "CLANG64 is not supported: Flang cannot use MS-MPI MPI_IN_PLACE the way MUMPS needs." >&2
    exit 1
fi

prefix="${MINGW_PACKAGE_PREFIX:?MINGW_PACKAGE_PREFIX is not set}"

pacman -S --needed --noconfirm \
    make \
    python \
    patch \
    diffutils \
    pkgconf \
    "${prefix}-toolchain" \
    "${prefix}-gcc-fortran" \
    "${prefix}-cmake" \
    "${prefix}-ninja" \
    "${prefix}-pkgconf" \
    "${prefix}-openblas" \
    "${prefix}-metis" \
    "${prefix}-parmetis" \
    "${prefix}-scalapack" \
    "${prefix}-msmpi" \
    "${prefix}-yaml-cpp" \
    "${prefix}-gtest"

for tool in mpicc mpicxx mpifort gfortran; do
    if ! command -v "$tool" >/dev/null 2>&1; then
        echo "MS-MPI did not provide ${tool}." >&2
        echo "MUMPS and PETSc need the Fortran MPI wrapper. FemEM cannot be built until ${prefix}-msmpi ships mpifort." >&2
        exit 1
    fi
done

# Pacman ships the import library and the Fortran wrapper DLL. The C runtime
# msmpi.dll comes from the Microsoft MPI installer, not from this package.
if [[ ! -f "/c/MicrosoftMPI/Bin/msmpi.dll" && ! -f "/c/Program Files/Microsoft MPI/Bin/msmpi.dll" && ! -f "/c/Program Files (x86)/Microsoft MPI/Bin/msmpi.dll" && ! -f "/c/Windows/System32/msmpi.dll" ]]; then
    echo "Microsoft MPI runtime (msmpi.dll) is not installed." >&2
    echo "Install https://github.com/microsoft/Microsoft-MPI/releases/download/v10.1.1/msmpisetup.exe" >&2
    echo "and leave its Bin directory on PATH. Linking can succeed without it; running the tests cannot." >&2
    exit 1
fi

root="$(cd "$(dirname "$0")/.." && pwd)"
python3 "${root}/extern/install.py" --platform msys2 --prefix "${root}/extern/prefix" "$@"

echo
echo "Next, from this same shell:"
echo "  cmake --preset msys2"
echo "  cmake --build --preset msys2"
echo "  ctest --preset msys2"

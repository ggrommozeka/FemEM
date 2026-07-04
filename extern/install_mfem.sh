#!/usr/bin/env bash
# install_mfem.sh — Build and install MFEM.
set -euo pipefail

if [ -z "${SUDO:-}" ]; then
    SUDO=""
    if [ "$(id -u)" -ne 0 ]; then
        SUDO="sudo"
    fi
fi

SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
SOURCES_DIR="$SCRIPT_DIR/sources"

PREFIX="${PREFIX:-/opt/mfem}"
OPENMPI_PREFIX="${OPENMPI_PREFIX:-/opt/openmpi}"
OPENBLAS_PREFIX="${OPENBLAS_PREFIX:-/opt/openblas}"
HYPRE_PREFIX="${HYPRE_PREFIX:-/opt/hypre}"
METIS_PREFIX="${METIS_PREFIX:-/opt/metis}"
PARMETIS_PREFIX="${PARMETIS_PREFIX:-/opt/parmetis}"
SCALAPACK_PREFIX="${SCALAPACK_PREFIX:-/opt/scalapack}"
MUMPS_PREFIX="${MUMPS_PREFIX:-/opt/mumps}"
PETSC_PREFIX="${PETSC_PREFIX:-/opt/petsc}"
SLEPC_PREFIX="${SLEPC_PREFIX:-/opt/slepc}"

for arg in "$@"; do
    case "$arg" in
        --prefix=*) PREFIX="${arg#--prefix=}" ;;
        --openmpi-prefix=*) OPENMPI_PREFIX="${arg#--openmpi-prefix=}" ;;
        --openblas-prefix=*) OPENBLAS_PREFIX="${arg#--openblas-prefix=}" ;;
        --hypre-prefix=*) HYPRE_PREFIX="${arg#--hypre-prefix=}" ;;
        --metis-prefix=*) METIS_PREFIX="${arg#--metis-prefix=}" ;;
        --parmetis-prefix=*) PARMETIS_PREFIX="${arg#--parmetis-prefix=}" ;;
        --scalapack-prefix=*) SCALAPACK_PREFIX="${arg#--scalapack-prefix=}" ;;
        --mumps-prefix=*) MUMPS_PREFIX="${arg#--mumps-prefix=}" ;;
        --petsc-prefix=*) PETSC_PREFIX="${arg#--petsc-prefix=}" ;;
        --slepc-prefix=*) SLEPC_PREFIX="${arg#--slepc-prefix=}" ;;
    esac
done

SRC_DIR="$SOURCES_DIR/mfem-4.9"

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

# Patch: enable C language support in XSDK
sed -i 's/set(XSDK_ENABLE_C OFF)/set(XSDK_ENABLE_C ON)/' CMakeLists.txt

mkdir -p build && cd build

cmake .. \
    -DBUILD_SHARED_LIBS=ON \
    -DMFEM_USE_EXCEPTIONS=YES \
    -DHYPRE_DIR="$HYPRE_PREFIX/lib/" \
    -DHYPRE_INCLUDE_DIRS="$HYPRE_PREFIX/include/" \
    -DHYPRE_LIBRARIES="$HYPRE_PREFIX/lib/libHYPRE.so" \
    -DCMAKE_BUILD_TYPE=Release \
    -DCMAKE_C_COMPILER="$OPENMPI_PREFIX/bin/mpicc" \
    -DCMAKE_CXX_COMPILER="$OPENMPI_PREFIX/bin/mpicxx" \
    -DCMAKE_Fortran_COMPILER="$OPENMPI_PREFIX/bin/mpifort" \
    -DMFEM_USE_OPENMP=NO \
    -DMFEM_USE_MPI=YES \
    -DMFEM_USE_METIS=YES \
    -DMFEM_USE_METIS_5=YES \
    -DMETIS_DIR="$METIS_PREFIX/" \
    -DMETIS_INCLUDE_DIRS="$METIS_PREFIX/include/" \
    -DMETIS_LIBRARIES="$METIS_PREFIX/lib/libmetis.so" \
    -DParMETIS_DIR="$PARMETIS_PREFIX/" \
    -DParMETIS_INCLUDE_DIRS="$PARMETIS_PREFIX/include/" \
    -DParMETIS_LIBRARIES="$PARMETIS_PREFIX/lib/libparmetis.so" \
    -DBLAS_LIBRARIES="$OPENBLAS_PREFIX/lib/libopenblas.a;$OPENBLAS_PREFIX/lib/libblas.a" \
    -DVERBOSE=YES \
    -DCMAKE_INSTALL_PREFIX="$PREFIX" \
    -DMFEM_USE_LAPACK=NO \
    -DScaLAPACK_DIR="$SCALAPACK_PREFIX/" \
    -DMFEM_USE_MUMPS=YES \
    -DMUMPS_DIR="$MUMPS_PREFIX/" \
    -DMFEM_USE_PETSC=YES \
    -DPETSC_DIR="$PETSC_PREFIX" \
    -DPETSC_ARCH= \
    -DPETSC_INCLUDE_DIRS="$PETSC_PREFIX/include/" \
    -DPETSC_LIBRARIES="$PETSC_PREFIX/lib/libpetsc.so" \
    -DPETSC_EXECUTABLE_RUNS=ON \
    -DMFEM_USE_SLEPC=YES \
    -DSLEPC_DIR="$SLEPC_PREFIX" \
    -DSLEPC_INCLUDE_DIRS="$SLEPC_PREFIX/include/" \
    -DSLEPC_LIBRARIES="$SLEPC_PREFIX/lib/libslepc.so" \
    -DCMAKE_PREFIX_PATH="$PREFIX/.." \
    -DScaLAPACK_IMPORT_CONFIG=NOCONFIG

make -j"$(nproc)"
$SUDO make install

echo ""
echo "MFEM installed to: $PREFIX"

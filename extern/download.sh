#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
ARCHIVES_DIR="$SCRIPT_DIR/archives"
SOURCES_DIR="$SCRIPT_DIR/sources"

mkdir -p "$ARCHIVES_DIR" "$SOURCES_DIR"

cd "$ARCHIVES_DIR"

echo "=== Downloading OpenMPI 5.0.10 ==="
wget -nc https://download.open-mpi.org/release/open-mpi/v5.0/openmpi-5.0.10.tar.gz

echo "=== Downloading OpenBLAS 0.3.31 ==="
wget -nc https://github.com/OpenMathLib/OpenBLAS/archive/refs/tags/v0.3.31.tar.gz -O v0.3.31.tar.gz

echo "=== Cloning GKlib ==="
if [ ! -d "$SOURCES_DIR/GKlib" ]; then
    git clone https://github.com/KarypisLab/GKlib.git "$SOURCES_DIR/GKlib"
fi

echo "=== Downloading METIS 5.2.1 ==="
wget -nc https://github.com/KarypisLab/METIS/archive/refs/tags/v5.2.1.tar.gz

echo "=== Cloning ParMETIS ==="
if [ ! -d "$SOURCES_DIR/ParMETIS" ]; then
    git clone https://github.com/KarypisLab/ParMETIS.git "$SOURCES_DIR/ParMETIS"
fi

echo "=== Downloading ScaLAPACK 2.2.2 ==="
wget -nc https://github.com/Reference-ScaLAPACK/scalapack/archive/refs/tags/v2.2.2.tar.gz

echo "=== Downloading Hypre 3.1.0 ==="
wget -nc https://github.com/hypre-space/hypre/archive/refs/tags/v3.1.0.tar.gz

echo "=== Cloning MUMPS superbuild ==="
if [ ! -d "$SOURCES_DIR/mumps-superbuild" ]; then
    git clone https://github.com/scivision/mumps-superbuild.git "$SOURCES_DIR/mumps-superbuild"
fi

echo "=== Downloading PETSc 3.24.5 ==="
wget -nc https://web.cels.anl.gov/projects/petsc/download/release-snapshots/petsc-3.24.5.tar.gz

echo "=== Downloading SLEPc 3.24.3 ==="
wget -nc https://github.com/slepc/slepc/archive/refs/tags/v3.24.3.tar.gz

echo "=== Downloading MFEM 4.9 ==="
wget -nc https://github.com/mfem/mfem/archive/refs/tags/v4.9.tar.gz

echo "=== Cloning GoogleTest ==="
if [ ! -d "$SOURCES_DIR/googletest" ]; then
    git clone https://github.com/google/googletest.git "$SOURCES_DIR/googletest"
fi

echo ""
echo "=== Extracting archives ==="

cd "$SOURCES_DIR"

for archive in "$ARCHIVES_DIR"/*.tar.gz; do
    name="$(basename "$archive" .tar.gz)"
    case "$name" in
        v0.3.31) dir="OpenBLAS-0.3.31" ;;
        v2.2.2) dir="scalapack-2.2.2" ;;
        v3.1.0) dir="hypre-3.1.0" ;;
        v3.24.3) dir="slepc-3.24.3" ;;
        v4.9) dir="mfem-4.9" ;;
        v5.2.1) dir="METIS-5.2.1" ;;
        openmpi-5.0.10) dir="openmpi-5.0.10" ;;
        petsc-3.24.5) dir="petsc-3.24.5" ;;
        *) dir="$name" ;;
    esac
    if [ ! -d "$SOURCES_DIR/$dir" ]; then
        echo "Extracting $archive -> $dir"
        tar -xzf "$archive"
    else
        echo "Already extracted: $dir"
    fi
done

echo ""
echo "=== Download complete ==="
echo "Archives: $ARCHIVES_DIR"
echo "Sources:  $SOURCES_DIR"

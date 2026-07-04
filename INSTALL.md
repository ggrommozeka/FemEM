# Building and Installing MFEM GTest Example

## Prerequisites

| Library        | Default Path     | CMake Variable     |
|----------------|------------------|--------------------|
| MFEM           | `/opt/mfem`      | `MFEM_PREFIX`      |
| MUMPS          | `/opt/mumps`     | `MUMPS_PREFIX`     |
| HYPRE          | `/opt/hypre`     | `HYPRE_PREFIX`     |
| METIS          | `/opt/metis`     | `METIS_PREFIX`     |
| ParMETIS       | `/opt/parmetis`  | `PARMETIS_PREFIX`  |
| GKlib          | `/opt/gklib`     | `GKLIB_PREFIX`     |
| ScaLAPACK      | `/opt/scalapack` | `SCALAPACK_PREFIX` |
| PETSc          | `/opt/petsc`     | `PETSC_PREFIX`     |
| SLEPc          | `/opt/slepc`     | `SLEPC_PREFIX`     |
| OpenMPI        | `/opt/openmpi`   | `OPENMPI_PREFIX`   |
| OpenBLAS       | `/opt/openblas`  | `OPENBLAS_PREFIX`  |
| GoogleTest     | `/opt/googletest`| `GTest_DIR`        |

C++20 compiler (GCC 10+ or Clang 12+) and CMake 3.5+ are required.

## Building Dependencies

All source codes are stored in the `extern/` directory. Scripts automate downloading
and building every dependency.

### Installation via install.py (recommended)

Download sources first:

```bash
cd extern && ./download.sh
```

Install all dependencies to `/opt`:

```bash
sudo python3 extern/install.py
```

Custom prefix:

```bash
sudo python3 extern/install.py --prefix=/custom/opt
```

Install specific libraries (dependencies are resolved automatically):

```bash
sudo python3 extern/install.py --only=openmpi,hypre,mfem
```

Skip already installed libraries:

```bash
sudo python3 extern/install.py --resume
```

Other options:

| Flag              | Description                                |
|-------------------|--------------------------------------------|
| `--prefix`        | Installation prefix (default: `/opt`)      |
| `--only`          | Comma-separated list of libraries          |
| `--list`          | List available libraries and exit          |
| `--resume`        | Skip already installed libraries           |
| `--skip-download` | Skip the download check                    |
| `--dry-run`       | Show build plan without building           |

**Sudo:** installing to `/opt` requires root — run with `sudo`. User-writable
prefixes (e.g. `~/opt`) do not need sudo.

### Manual build (reference)

The steps below describe the build process for each dependency. The install
scripts in `extern/` perform exactly these steps.

0. Prerequisites
```bash
sudo apt install build-essential gfortran wget curl hwloc libhwloc-dev libevent-dev libpmix-dev
```

1. OpenMPI:
```bash
wget https://download.open-mpi.org/release/open-mpi/v5.0/openmpi-5.0.10.tar.gz

tar -xzf openmpi-5.0.10.tar.gz

cd openmpi-5.0.10
mkdir build && cd build

../configure --prefix=/opt/openmpi CC=/usr/bin/gcc CXX=/usr/bin/g++ FC=/usr/bin/gfortran

sudo make all install
```

(optional)
```bash

sudo nano ~/.bashrc
```
Add this:
```bash
export MPI_HOME=/opt/openmpi
export PATH=$MPI_HOME/bin:$PATH
export LD_LIBRARY_PATH=$MPI_HOME/lib:$LD_LIBRARY_PATH
```

2. OpenBLAS
```bash
wget https://github.com/OpenMathLib/OpenBLAS/archive/refs/tags/v0.3.31.tar.gz

tar -xf v0.3.31.tar.gz

cd OpenBLAS-0.3.31/

make -j`nproc` PREFIX=/opt/openblas/ USE_OPENMP=0 CC=/usr/bin/gcc FC=/usr/bin/gfortran

sudo make install PREFIX=/opt/openblas/

sudo cp /opt/openblas/lib/libopenblas.a /opt/openblas/lib/libblas.a
```

3. Hypre
```bash
wget https://github.com/hypre-space/hypre/archive/refs/tags/v3.1.0.tar.gz

tar -xf v3.1.0.tar.gz

cd hypre-3.1.0/src

CC=/opt/openmpi/bin/mpicc CXX=/opt/openmpi/bin/mpicxx F77=/opt/openmpi/bin/mpif90 ./configure --disable-fortran --prefix=/opt/hypre/ --enable-shared

# Use it for complex values support:
#--enable-complex

sudo make install -j`nproc`
```

4. ScaLAPACK
```bash
wget https://github.com/Reference-ScaLAPACK/scalapack/archive/refs/tags/v2.2.2.tar.gz

tar -xf v2.2.2.tar.gz

cd scalapack-2.2.2/
mkdir build && cd build

cmake .. \
 -DCMAKE_INSTALL_PREFIX=/opt/scalapack \
 -DCMAKE_PREFIX_PATH="/opt/openmpi;/opt/openblas" \
 -DCMAKE_C_COMPILER=/opt/openmpi/bin/mpicc \
 -DCMAKE_CXX_COMPILER=/opt/openmpi/bin/mpicxx \
 -DCMAKE_Fortran_COMPILER=/opt/openmpi/bin/mpifort \
 -DBLAS_LIBRARIES=/opt/openblas/lib/libopenblas.so \
 -DLAPACK_LIBRARIES=/opt/openblas/lib/libopenblas.so \
 -DCMAKE_C_FLAGS="-fpermissive" \
 -DCMAKE_Fortran_FLAGS="-fallow-argument-mismatch" \
 -DBUILD_SHARED_LIBS=ON \
 -DCMAKE_POSITION_INDEPENDENT_CODE=ON \
 -DCMAKE_VERBOSE_MAKEFILE=ON

sudo make install
```

5. Metis + ParMETIS

```bash
git clone https://github.com/KarypisLab/GKlib.git
cd GKlib-5.1.1
make config prefix=/opt/metis shared=1
make -j$(nproc)
sudo make install
```

```bash
wget https://github.com/KarypisLab/METIS/archive/refs/tags/v5.2.1.tar.gz
tar -xf v5.2.1.tar.gz
cd METIS-5.2.1
make config prefix=/opt/metis gklib_path=/opt/gklib shared=1
make -j$(nproc)
sudo make install
```

```bash
git clone https://github.com/KarypisLab/ParMETIS.git
cd ParMETIS

make config \
  cc=/opt/openmpi/bin/mpicc \
  cxx=/opt/openmpi/bin/mpicxx \
  prefix=/opt/parmetis \
  gklib_path=/opt/metis \
  metis_path=/opt/metis \
  shared=1

make -j$(nproc)
sudo make install
```
6. MUMPS
```bash
git clone https://github.com/scivision/mumps-superbuild.git
cd mumps-superbuild
mkdir build && cd build

cmake .. \
  -DCMAKE_INSTALL_PREFIX=/opt/mumps \
  -DCMAKE_BUILD_TYPE=Release \
  -DBUILD_SHARED_LIBS=ON \
  -DMUMPS_parallel=ON \
  -DCMAKE_C_COMPILER=/opt/openmpi/bin/mpicc \
  -DCMAKE_CXX_COMPILER=/opt/openmpi/bin/mpicxx \
  -DCMAKE_Fortran_COMPILER=/opt/openmpi/bin/mpif90 \
  -DLAPACK_VENDOR=OpenBLAS \
  -DCMAKE_PREFIX_PATH=/opt/openblas \
  -DSCALAPACK_ROOT=/opt/scalapack \
  -DCMAKE_VERBOSE_MAKEFILE=ON \
  -DBUILD_SINGLE=ON \
  -DBUILD_DOUBLE=ON \
  -DBUILD_COMPLEX=ON \
  -DBUILD_COMPLEX16=ON

cmake --build . -j$(nproc)
sudo cmake --install .
```

7. PETSc
```bash
wget https://web.cels.anl.gov/projects/petsc/download/release-snapshots/petsc-3.24.5.tar.gz

tar -xzf petsc-3.24.5.tar.gz

cd petsc-3.24.5

./configure \
    --prefix=/opt/petsc \
    --with-cc=/opt/openmpi/bin/mpicc \
    --with-cxx=/opt/openmpi/bin/mpicxx \
    --with-fc=/opt/openmpi/bin/mpifort \
    --with-blaslapack-dir=/opt/openblas \
    --with-scalapack-dir=/opt/scalapack \
    --with-hypre-dir=/opt/hypre \
    --with-mumps-dir=/opt/mumps \
    --with-metis=1 \
    --with-metis-include=/opt/metis/include \
    --with-metis-lib="-L/opt/metis/lib -L/opt/gklib/lib -lmetis -lGKlib" \
    --with-parmetis=1 \
    --with-parmetis-include=/opt/parmetis/include \
    --with-parmetis-lib="-L/opt/parmetis/lib -L/opt/metis/lib -lparmetis -lmetis -lGKlib" \
    --with-mpi=1 \
    --with-shared-libraries=1 \
    --with-debugging=0 \
    --download-fblaslapack=0 \
    COPTFLAGS="-O3 -march=native" \
    CXXOPTFLAGS="-O3 -march=native" \
    FOPTFLAGS="-O3 -march=native"

make all -j$(nproc)
sudo make install
```

8. SLEPc
```bash
wget https://github.com/slepc/slepc/archive/refs/tags/v3.24.3.tar.gz

tar -xzf v3.24.3.tar.gz

cd slepc-3.24.3

export PETSC_DIR=/opt/petsc

./configure --prefix=/opt/slepc

make all -j$(nproc)

sudo make install SLEPC_DIR=$PWD PETSC_DIR=/opt/petsc
```

9. MFEM

```bash
wget https://github.com/mfem/mfem/archive/refs/tags/v4.9.tar.gz

tar -xf v4.9.tar.gz

cd mfem-4.9
```
!!! PATCH for CMakeLists.txt: change `set(XSDK_ENABLE_C OFF)` to `set(XSDK_ENABLE_C ON)`
```bash
sed -i 's/set(XSDK_ENABLE_C OFF)/set(XSDK_ENABLE_C ON)/' CMakeLists.txt
```

```bash
mkdir build && cd build

cmake .. \
  -DBUILD_SHARED_LIBS=ON \
	-DMFEM_USE_EXCEPTIONS=YES \
	-DHYPRE_DIR=/opt/hypre/lib/ \
	-DHYPRE_INCLUDE_DIRS=/opt/hypre/include/ \
	-DHYPRE_LIBRARIES=/opt/hypre/lib/libHYPRE.so \
	-DCMAKE_BUILD_TYPE=Release \
	-DCMAKE_C_COMPILER=/opt/openmpi/bin/mpicc \
	-DCMAKE_CXX_COMPILER=/opt/openmpi/bin/mpicxx \
	-DMFEM_USE_OPENMP=NO \
	-DMFEM_USE_MPI=YES \
	-DMFEM_USE_METIS=YES \
	-DMFEM_USE_METIS_5=YES \
	-DMETIS_DIR=/opt/metis/ \
	-DMETIS_INCLUDE_DIRS=/opt/metis/include/ \
	-DMETIS_LIBRARIES=/opt/metis/lib/libmetis.so \
	-DParMETIS_DIR=/opt/parmetis/ \
	-DParMETIS_INCLUDE_DIRS=/opt/parmetis/include/ \
	-DParMETIS_LIBRARIES=/opt/parmetis/lib/libparmetis.so \
	-DBLAS_LIBRARIES="/opt/openblas/lib/libopenblas.a;/opt/openblas/lib/libblas.a" \
	-DVERBOSE=YES \
	-DCMAKE_INSTALL_PREFIX=/opt/mfem \
	-DMFEM_USE_LAPACK=NO \
	-DScaLAPACK_DIR=/opt/scalapack/ \
	-DMFEM_USE_MUMPS=YES \
	-DMUMPS_DIR=/opt/mumps/ \
	-DMFEM_USE_PETSC=YES \
  -DPETSC_DIR=/opt/petsc \
	-DPETSC_ARCH= \
	-DPETSC_INCLUDE_DIRS=/opt/petsc/include/ \
	-DPETSC_LIBRARIES=/opt/petsc/lib/libpetsc.so \
  -DPETSC_EXECUTABLE_RUNS=ON \
	-DMFEM_USE_SLEPC=YES \
  -DSLEPC_DIR=/opt/slepc \
  -DSLEPC_INCLUDE_DIRS=/opt/slepc/include/ \
	-DSLEPC_LIBRARIES=/opt/slepc/lib/libslepc.so \
	-DCMAKE_PREFIX_PATH=/opt/ \
	-DScaLAPACK_IMPORT_CONFIG=NOCONFIG

make -j$(nproc)
sudo make install
```

10. GoogleTest

```bash
git clone https://github.com/google/googletest.git
cd googletest
mkdir build && cd build
cmake .. -DCMAKE_INSTALL_PREFIX=/opt/googletest
make -j$(nproc)
sudo make install
```

## Quick Start

```bash
mkdir build && cd build
cmake .. -DCMAKE_BUILD_TYPE=Release -DGTest_DIR=/opt/googletest
make -j$(nproc)
```

## Full CMake Command with All Flags

```bash
cmake .. \
    -DCMAKE_BUILD_TYPE=Release \
    -DCMAKE_INSTALL_PREFIX=/path/to/install \
    -DGTest_DIR=/opt/googletest \
    -DMFEM_PREFIX=/opt/mfem \
    -DMUMPS_PREFIX=/opt/mumps \
    -DHYPRE_PREFIX=/opt/hypre \
    -DMETIS_PREFIX=/opt/metis \
    -DPARMETIS_PREFIX=/opt/parmetis \
    -DGKLIB_PREFIX=/opt/gklib \
    -DSCALAPACK_PREFIX=/opt/scalapack \
    -DPETSC_PREFIX=/opt/petsc \
    -DSLEPC_PREFIX=/opt/slepc \
    -DOPENMPI_PREFIX=/opt/openmpi \
    -DOPENBLAS_PREFIX=/opt/openblas
```

| Flag                    | Description                              | Default         |
|-------------------------|------------------------------------------|-----------------|
| `-DCMAKE_BUILD_TYPE`    | Build type: `Release`, `Debug`, `RelWithDebInfo` | —       |
| `-DCMAKE_INSTALL_PREFIX`| Install directory for `make install`     | `install/build/`|
| `-DGTest_DIR`           | Path to GoogleTest                       | auto-detect     |
| `-DMFEM_PREFIX`         | Path to MFEM                             | `/opt/mfem`     |
| `-DMUMPS_PREFIX`        | Path to MUMPS                            | `/opt/mumps`    |
| `-DHYPRE_PREFIX`        | Path to HYPRE                            | `/opt/hypre`    |
| `-DMETIS_PREFIX`        | Path to METIS                            | `/opt/metis`    |
| `-DPARMETIS_PREFIX`     | Path to ParMETIS                         | `/opt/parmetis` |
| `-DGKLIB_PREFIX`        | Path to GKlib                            | `/opt/gklib`    |
| `-DSCALAPACK_PREFIX`    | Path to ScaLAPACK                        | `/opt/scalapack`|
| `-DPETSC_PREFIX`        | Path to PETSc                            | `/opt/petsc`    |
| `-DSLEPC_PREFIX`        | Path to SLEPc                            | `/opt/slepc`    |
| `-DOPENMPI_PREFIX`      | Path to OpenMPI                          | `/opt/openmpi`  |
| `-DOPENBLAS_PREFIX`     | Path to OpenBLAS                         | `/opt/openblas` |

## Installation

```bash
make install
```

Binary installed to: `install/build/mfem_test`

Custom location:
```bash
cmake .. -DCMAKE_INSTALL_PREFIX=/custom/path
make -j$(nproc)
make install
```

## Running Tests

```bash
./build/mfem_test                              # run all tests
./build/mfem_test --gtest_list_tests           # list available tests
./build/mfem_test --gtest_filter="MFEM_SLAU.*" # run specific suite
cd build && ctest                              # via ctest
```

## Build Types

| Type           | Flag                                  | Description                     |
|----------------|---------------------------------------|---------------------------------|
| Release        | `-DCMAKE_BUILD_TYPE=Release`          | Optimized, no debug info        |
| Debug          | `-DCMAKE_BUILD_TYPE=Debug`            | No optimization, full debug info|
| RelWithDebInfo | `-DCMAKE_BUILD_TYPE=RelWithDebInfo`   | Optimized with debug info       |

## Rebuilding

```bash
cd build && make -j$(nproc)
```

Full rebuild:
```bash
rm -rf build && mkdir build && cd build
cmake .. -DCMAKE_BUILD_TYPE=Release -DGTest_DIR=/opt/googletest
make -j$(nproc)
```

## Troubleshooting

**CMake cannot find a library:** Ensure the `-D` path points to a directory containing `lib/` and `include/` subdirectories.

**Runtime error: library not found:**
```bash
export LD_LIBRARY_PATH=/opt/mfem/lib:/opt/hypre/lib:/opt/openmpi/lib:$LD_LIBRARY_PATH
./build/mfem_test
```

**MUMPS link errors with GCC:** Ensure `gfortran` and OpenMPI development packages are installed.

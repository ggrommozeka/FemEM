# Building FemEM

FemEM builds against one dependency prefix. CMake looks only at
`CMAKE_PREFIX_PATH`. Nothing is hard-coded to `/opt`, and you do not export
`LD_LIBRARY_PATH` or `PETSC_DIR`.

Versions and configure flags are pinned in [`extern/manifest.py`](extern/manifest.py).

| Library | Version | Notes |
| --- | --- | --- |
| OpenMPI | 5.0.10 | Linux only. MSYS2 uses MS-MPI from pacman |
| OpenBLAS | 0.3.31 | `DYNAMIC_ARCH=1`, so the library is not tied to the build CPU |
| GKlib | `a4aeab5` | Linux only. MSYS2 METIS already contains GKlib |
| METIS | 5.2.1 | 32-bit indices. `-march=native` and `-Werror` are stripped |
| ParMETIS | `fc99804` | Linux only. MSYS2 uses the pacman package |
| ScaLAPACK | 2.2.2 | Linux only. MSYS2 uses the pacman package |
| HYPRE | 3.1.0 | Real scalars, no Fortran |
| MUMPS | 5.7.3 (superbuild 5.7.3.1) | s, d, c, and z, parallel, PORD ordering |
| PETSc | 3.24.5 | **Real** double precision, with HYPRE, MUMPS, METIS, ParMETIS |
| SLEPc | 3.24.3 | Same scalar type as PETSc |
| yaml-cpp | 0.8.0 | MSYS2 uses the pacman package |
| GoogleTest | 1.15.2 | Static. MSYS2 uses the pacman package |
| MFEM | 4.9 | MPI, METIS, HYPRE, MUMPS, PETSc, SLEPc |

PETSc and SLEPc stay real. The solvers assemble complex electromagnetics as
real HYPRE blocks and real SLEPc operators, then factor that real system
with MUMPS through PETSc (`MATSOLVERMUMPS`). A complex `PetscScalar` build
(`--with-scalar-type=complex`, Spack `petsc+complex`, MSYS2 `petsc-zmo`)
does not match these sources. MUMPS is still built in complex arithmetic
because the library drop contains `zmumps` and `cmumps` alongside `dmumps`.

## Linux

From a Debian or Ubuntu machine:

```bash
scripts/build-linux.sh
ctest --preset linux --output-on-failure
```

`scripts/build-linux.sh --test` runs the tests in the same command. The script
installs `build-essential`, `gfortran`, `cmake`, `ninja-build`, `pkg-config`,
`python3`, `perl`, and `ca-certificates` (with `sudo` when you are not root),
builds dependencies into `extern/prefix`, then configures and builds the
`linux` preset. `--skip-system-packages` skips `apt-get`. `--help` lists the
other options.

The same steps by hand:

```bash
sudo apt-get install build-essential gfortran cmake ninja-build pkg-config python3 perl ca-certificates
python3 extern/install.py
cmake --preset linux
cmake --build --preset linux
ctest --preset linux --output-on-failure
```

The presets compile with `gcc`, `g++`, and `gfortran`, the same compilers
the dependencies were built with. Debian 12's g++ 12 is enough. The sources
do not use `<format>`, which that library does not ship.

`extern/install.py` writes stamps under the prefix and skips a library whose
version and recipe have not changed. `--rebuild` builds again. `--only petsc`
builds that library and the dependencies it still needs. `./install.sh` is
the same configure, build, and install once the prefix exists.

A different prefix:

```bash
python3 extern/install.py --prefix "$HOME/femem-deps"
```

Put the preset from the end of this file in `CMakeUserPresets.json`
(gitignored) and point `CMAKE_PREFIX_PATH` at that directory, then
`cmake --preset local`.

Installed binaries record that prefix's `lib` directory as their RUNPATH,
so the test executables find `libpetsc.so` and the rest without
`LD_LIBRARY_PATH` and without copying those libraries into the install tree.

## MSYS2 (UCRT64 or MINGW64)

Open a **UCRT64** or **MINGW64** shell, not the plain MSYS shell and not
CLANG64. From the repository:

```bash
scripts/build-msys2.sh
ctest --preset msys2 --output-on-failure
```

`scripts/build-msys2.sh --test` runs the tests in the same command.
`extern/msys2-setup.sh` is the same script. `--help` lists
`--jobs`, `--skip-system-packages`, `--skip-deps`, and `--clean`.

The script installs, with pacman:

`toolchain`, `gcc-fortran` (the toolchain group does not install `gfortran`),
`cmake`, `ninja`, `pkgconf`, `openblas`, `metis`, `parmetis`,
`scalapack`, `msmpi`, `yaml-cpp`, `gtest`

and builds HYPRE, MUMPS, PETSc, SLEPc, and MFEM into `extern/prefix`.
HYPRE is configured as `x86_64-w64-mingw32` because MSYS2's `config.site`
leaves the host triplet empty. Its public bit helper calls `ffs()` with no
declaration, which UCRT64 GCC 14 rejects in every consumer of the header, so
the recipe switches that call to `__builtin_ffs` before install. The MSYS2
build defines `_USE_MATH_DEFINES`, because that same strict C++ mode hides
`M_PI`. The MINGW link wraps the later static libraries in `--start-group`
so HYPRE can see MS-MPI, and it forces `MatCreateNormalHermitian` undefined
so that PETSc object is extracted before SLEPc. MUMPS is pointed at
`include/openblas`, which is where the UCRT64 OpenBLAS headers live, and
its parallel analysis modules use the MPI module instead of `mpif.h`
because gfortran rejects MS-MPI's `dllimport` handles inside a module.
PETSc and SLEPc are configured with `/usr/bin/python3` (MSYS Python);
UCRT64's `python3` on `PATH` is MinGW CPython, which PETSc rejects.
PETSc and MFEM are static. OpenBLAS, METIS, and the other pacman libraries
stay DLLs in the UCRT64 `bin` directory. Pacman's `msmpi` package ships the
import library and `libmsmpifec.dll` only. `msmpi.dll` comes from the
Microsoft MPI runtime. `scripts/build-msys2.sh` downloads
`msmpisetup.exe` (v10.1.1), installs the SDK under `C:\MicrosoftMPI`, then
runs the nested `Redist\MSMpiSetup.exe`, which is the package that writes
`msmpi.dll`. That installer needs an elevated shell; otherwise the script
prints the commands to run from an administrator PowerShell. CMake prepends
the directory that contains `msmpi.dll` (`C:\MicrosoftMPI\Bin`,
`C:\Program Files\Microsoft MPI\Bin`, or `C:\Windows\System32`) to the test
`PATH` when the DLL is there at configure time. Launching the
same executable from `cmd.exe` also needs `C:\msys64\ucrt64\bin` on `PATH`.

### What pacman already ships, and why FemEM does not use all of it

These packages exist and are real native MinGW builds. They are the wrong
build for this code:

- **MFEM** (`mingw-w64-mfem`) is serial. Its PKGBUILD sets
  `MFEM_USE_MPI`, `MFEM_USE_HYPRE`, `MFEM_USE_PETSC`, `MFEM_USE_SLEPC`, and
  `MFEM_USE_MUMPS` all to `OFF`.
- **PETSc** is a matrix of static flavors. The MPI real double library is
  `petsc-dmo` (`pkg-config petsc-dmo`). It is built with `--with-cxx=0` and
  **without MUMPS or HYPRE**. `petsc-zmo` is the complex MPI flavor, which
  this code does not use either.
- **SLEPc** follows those PETSc flavors, so it has the same gap.
- **MUMPS** is built (including an MPI flavor) but the libraries are named
  `libmumps-dmo` rather than `libdmumps`. PETSc's `--with-mumps-dir` looks
  for the upstream names, so the setup script builds upstream MUMPS into
  the prefix instead of pointing PETSc at the pacman library.
- **HYPRE** in pacman is 2.33 and is not the 3.1.0 build used on Linux.
  The script builds 3.1.0.

The setup script stops if `mpifort` is missing. MUMPS and PETSc need the
MS-MPI Fortran wrapper that `mingw-w64-msmpi` provides. There is no native
OpenMPI on Windows. CLANG64 is out of scope: LLVM Flang cannot dllimport
MS-MPI's `MPI_IN_PLACE`, and MUMPS uses that symbol unless it is patched.

The GitHub Actions `MSYS2 UCRT64` job runs `scripts/build-msys2.sh` and
`ctest` on a clean Windows runner.

## Spack

[`spack.yaml`](spack.yaml) is an optional environment
(`mfem +mpi +petsc +slepc +mumps`, `petsc ~complex`). It is not required,
and it is not what CI runs. After `spack concretize && spack install`, point
a CMake user preset at the Spack view.

## Tests

`ctest --preset linux` runs:

- `run_project` on every project under `projects/<name>/project.yaml`
- `gamma_sheet`, `solve_3x3_system`, `eigen_test`, `hypre_test`

MPI is initialised inside each executable. Do not wrap them in `mpirun`.
Numerical tolerances are unchanged.

## Local preset

`CMakeUserPresets.json` is gitignored. A starting point:

```json
{
  "version": 3,
  "configurePresets": [
    {
      "name": "local",
      "inherits": "linux",
      "cacheVariables": {
        "CMAKE_PREFIX_PATH": "/home/you/femem-deps"
      }
    }
  ],
  "buildPresets": [{ "name": "local", "configurePreset": "local" }],
  "testPresets": [{ "name": "local", "configurePreset": "local" }]
}
```

The first prefix that contains `bin/mpicc` is used as `MPI_HOME` during
configure. You do not export it yourself.

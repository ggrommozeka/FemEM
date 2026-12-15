"""Pinned versions, URLs, and build options for FemEM's dependencies.

``install.py`` only downloads, orders, and runs these recipes. Edit this file
to change a version or a configure flag. Nothing here reads environment
variables or writes to ``/opt``.

PETSc and SLEPc are real double precision. FemEM assembles complex
electromagnetics as real HYPRE blocks and real SLEPc operators, then factors
the real system with MUMPS through PETSc. A complex ``PetscScalar`` build does
not match this code. MUMPS itself is still built in all four arithmetics
(s, d, c, z) because that is the library layout PETSc's MUMPS link expects.
"""

from __future__ import annotations

import re
import sys
from dataclasses import dataclass
from pathlib import Path


@dataclass(frozen=True)
class Package:
    name: str
    version: str
    url: str
    archive: str
    sha256: str
    src: str
    platforms: tuple[str, ...]
    deps: tuple[str, ...] = ()


# Archive names that already live in extern/archives/ are kept so a checkout
# does not download those tarballs again. Hashes are of those exact files.
PACKAGES: tuple[Package, ...] = (
    Package(
        "openmpi",
        "5.0.10",
        "https://download.open-mpi.org/release/open-mpi/v5.0/openmpi-5.0.10.tar.gz",
        "openmpi-5.0.10.tar.gz",
        "5692cc80554a7117c99eaa725d35100edd8bbf73423a5e265ff867979192df7d",
        "openmpi-5.0.10",
        ("linux",),
    ),
    Package(
        "openblas",
        "0.3.31",
        "https://github.com/OpenMathLib/OpenBLAS/archive/refs/tags/v0.3.31.tar.gz",
        "v0.3.31.tar.gz",
        "6dd2a63ac9d32643b7cc636eab57bf4e57d0ed1fff926dfbc5d3d97f2d2be3a6",
        "OpenBLAS-0.3.31",
        ("linux",),
    ),
    Package(
        "gklib",
        "a4aeab508ee27ae102ce9b5fcc268615d07eb400",
        "https://github.com/KarypisLab/GKlib/archive/a4aeab508ee27ae102ce9b5fcc268615d07eb400.tar.gz",
        "gklib-a4aeab5.tar.gz",
        "7297232906a9b1cf2c95e7fa6685f230e7ef4a0bce868e8e106f9dbd547838ae",
        "GKlib-a4aeab508ee27ae102ce9b5fcc268615d07eb400",
        ("linux",),
    ),
    Package(
        "metis",
        "5.2.1",
        "https://github.com/KarypisLab/METIS/archive/refs/tags/v5.2.1.tar.gz",
        "v5.2.1.tar.gz",
        "1a4665b2cd07edc2f734e30d7460afb19c1217c2547c2ac7bf6e1848d50aff7a",
        "METIS-5.2.1",
        ("linux",),
        ("gklib",),
    ),
    Package(
        "parmetis",
        "fc99804e3f043dd951e37775e30db697444816b8",
        "https://github.com/KarypisLab/ParMETIS/archive/fc99804e3f043dd951e37775e30db697444816b8.tar.gz",
        "parmetis-fc99804.tar.gz",
        "969817c1691ad0d2f2bcd9c2e6993d88d9da5b8ed20c253a66c36cc7df9cebdc",
        "ParMETIS-fc99804e3f043dd951e37775e30db697444816b8",
        ("linux",),
        ("metis", "gklib", "openmpi"),
    ),
    Package(
        "scalapack",
        "2.2.2",
        "https://github.com/Reference-ScaLAPACK/scalapack/archive/refs/tags/v2.2.2.tar.gz",
        "v2.2.2.tar.gz",
        "a2f0c9180a210bf7ffe126c9cb81099cf337da1a7120ddb4cbe4894eb7b7d022",
        "scalapack-2.2.2",
        ("linux",),
        ("openmpi", "openblas"),
    ),
    Package(
        "hypre",
        "3.1.0",
        "https://github.com/hypre-space/hypre/archive/refs/tags/v3.1.0.tar.gz",
        "v3.1.0.tar.gz",
        "a6879ae9375d95c26afd97141d61e7a8092807333bf40cd180b385aed7351b2d",
        "hypre-3.1.0",
        ("linux", "msys2"),
        ("openmpi",),
    ),
    Package(
        "mumps",
        "5.7.3.1",
        "https://github.com/scivision/mumps-superbuild/archive/refs/tags/v5.7.3.1.tar.gz",
        "mumps-superbuild-5.7.3.1.tar.gz",
        "e30c8f667ecd93443c4e6917c220404735d633798781d2bca03e5fa0b0dcaf5b",
        "mumps-superbuild-5.7.3.1",
        ("linux", "msys2"),
        ("openmpi", "openblas", "scalapack"),
    ),
    Package(
        "petsc",
        "3.24.5",
        "https://web.cels.anl.gov/projects/petsc/download/release-snapshots/petsc-3.24.5.tar.gz",
        "petsc-3.24.5.tar.gz",
        "b538efa53ebfa5c7a1c3ac9783a57852a74ce4fb436f0ee4802564503c67269f",
        "petsc-3.24.5",
        ("linux", "msys2"),
        ("openmpi", "openblas", "scalapack", "hypre", "mumps", "metis", "gklib", "parmetis"),
    ),
    Package(
        "slepc",
        "3.24.3",
        "https://github.com/slepc/slepc/archive/refs/tags/v3.24.3.tar.gz",
        "v3.24.3.tar.gz",
        "8d3f11dba98f0d825bc9710a9e34b5a0735c9eea571d23ea45d5e8e806529189",
        "slepc-3.24.3",
        ("linux", "msys2"),
        ("petsc",),
    ),
    Package(
        "yaml-cpp",
        "0.8.0",
        "https://github.com/jbeder/yaml-cpp/archive/refs/tags/0.8.0.tar.gz",
        "yaml-cpp-0.8.0.tar.gz",
        "fbe74bbdcee21d656715688706da3c8becfd946d92cd44705cc6098bb23b3a16",
        "yaml-cpp-0.8.0",
        ("linux",),
    ),
    Package(
        "googletest",
        "1.15.2",
        "https://github.com/google/googletest/archive/refs/tags/v1.15.2.tar.gz",
        "googletest-1.15.2.tar.gz",
        "7b42b4d6ed48810c5362c265a17faebe90dc2373c885e5216439d37927f02926",
        "googletest-1.15.2",
        ("linux",),
    ),
    Package(
        "mfem",
        "4.9",
        "https://github.com/mfem/mfem/archive/refs/tags/v4.9.tar.gz",
        "v4.9.tar.gz",
        "ea3ac13e182c09f05b414b03a9bef7a4da99d45d67ee409112b8f11058447a7c",
        "mfem-4.9",
        ("linux", "msys2"),
        (
            "openmpi",
            "openblas",
            "hypre",
            "metis",
            "parmetis",
            "gklib",
            "scalapack",
            "mumps",
            "petsc",
            "slepc",
        ),
    ),
)


def relax_karypis(src: Path) -> None:
    """Drop -march=native and -Werror from Karypis CMake files.

    Those flags make a library built on one CPU illegal on another, and
    -Werror breaks the same sources under a newer GCC. Generic x86-64 is the
    portable target. Test programs are not installed.
    """
    for path in src.rglob("*"):
        if not path.is_file() or path.suffix not in {".cmake", ".txt"}:
            continue
        if "build" in path.parts:
            continue
        text = path.read_text(errors="ignore")
        updated = text.replace("-march=native", "-march=x86-64 -mtune=generic")
        updated = re.sub(r"(?<![\w-])-Werror\b", "", updated)
        updated = updated.replace('add_subdirectory("programs")', "# programs omitted")
        updated = updated.replace("add_subdirectory(programs)", "# programs omitted")
        if updated != text:
            path.write_text(updated)


def _shared_flag(ctx) -> str:
    return "ON" if ctx.shared else "OFF"


def cmake_configure(ctx, source: Path, build: Path, extra: list[str]) -> None:
    """Configure a CMake project into ``build`` with the shared prefix options."""
    if build.exists():
        ctx.rmtree(build)
    rpath = str(ctx.prefix / "lib")
    link = f"-Wl,-rpath,{rpath} -Wl,--disable-new-dtags"
    args = [
        "cmake",
        "-S",
        str(source),
        "-B",
        str(build),
        "-G",
        "Ninja",
        "-DCMAKE_BUILD_TYPE=Release",
        f"-DCMAKE_INSTALL_PREFIX={ctx.prefix}",
        "-DCMAKE_INSTALL_LIBDIR=lib",
        f"-DCMAKE_PREFIX_PATH={ctx.prefix_list()}",
        f"-DBUILD_SHARED_LIBS={_shared_flag(ctx)}",
        "-DCMAKE_POSITION_INDEPENDENT_CODE=ON",
        f"-DCMAKE_INSTALL_RPATH={rpath}",
        "-DCMAKE_INSTALL_RPATH_USE_LINK_PATH=ON",
        f"-DCMAKE_BUILD_RPATH={rpath}",
        "-DCMAKE_POLICY_VERSION_MINIMUM=3.5",
    ]
    if ctx.platform == "linux":
        args.append(f"-DCMAKE_SHARED_LINKER_FLAGS={link}")
        args.append(f"-DCMAKE_EXE_LINKER_FLAGS={link}")
        args.append(f"-DCMAKE_MODULE_LINKER_FLAGS={link}")
    args.extend(extra)
    ctx.run(args)


def cmake_build_install(ctx, build: Path) -> None:
    ctx.run(["cmake", "--build", str(build), "-j", str(ctx.jobs)])
    ctx.run(["cmake", "--install", str(build)])


def _metis_link(ctx) -> str:
    """Link line PETSc wants for METIS plus GKlib when GKlib is separate."""
    parts = [f"-L{ctx.prefix / 'lib'}", "-lmetis"]
    if ctx.try_lib("GKlib") is not None:
        parts.append("-lGKlib")
    return " ".join(parts)


def _parmetis_link(ctx) -> str:
    parts = [f"-L{ctx.prefix / 'lib'}", "-lparmetis", "-lmetis"]
    if ctx.try_lib("GKlib") is not None:
        parts.append("-lGKlib")
    return " ".join(parts)


def _blas_library(ctx) -> str:
    found = ctx.try_lib("openblas")
    if found is None:
        raise SystemExit(f"OpenBLAS not found under {ctx.search_prefixes}")
    return str(found)


def build_openmpi(ctx, package: Package) -> None:
    source = ctx.source(package)
    build = source / "build"
    ctx.rmtree(build)
    build.mkdir(parents=True)
    ctx.run(
        [
            "../configure",
            f"--prefix={ctx.prefix}",
            f"--libdir={ctx.prefix / 'lib'}",
            "--enable-shared",
            "--disable-static",
            "--enable-mpi-fortran=yes",
            "--with-hwloc=internal",
            "--with-libevent=internal",
            "--with-pmix=internal",
            f"CC={ctx.tool('gcc')}",
            f"CXX={ctx.tool('g++')}",
            f"FC={ctx.tool('gfortran')}",
        ],
        cwd=build,
        link_rpath=True,
    )
    ctx.run(["make", "-j", str(ctx.jobs)], cwd=build, link_rpath=True)
    ctx.run(["make", "install"], cwd=build, link_rpath=True)


def build_openblas(ctx, package: Package) -> None:
    source = ctx.source(package)
    # DYNAMIC_ARCH picks a kernel at runtime, so a prefix built on one
    # machine still runs on another Debian host. USE_OPENMP=0 keeps the
    # solver stack off libgomp; pthreads stay available inside one process.
    variables = [
        f"PREFIX={ctx.prefix}",
        "USE_OPENMP=0",
        "NO_SHARED=0",
        "DYNAMIC_ARCH=1",
        "INTERFACE64=0",
        "NO_LAPACK=0",
        f"CC={ctx.tool('gcc')}",
        f"FC={ctx.tool('gfortran')}",
        f"LDFLAGS=-Wl,-rpath,{ctx.prefix / 'lib'} -Wl,--disable-new-dtags",
    ]
    ctx.run(["make", "-j", str(ctx.jobs), *variables], cwd=source)
    ctx.run(["make", "install", *variables], cwd=source)
    library = ctx.prefix / "lib" / "libopenblas.so"
    if not library.exists():
        raise SystemExit(f"OpenBLAS did not install {library}")
    for name in ("libblas.so", "liblapack.so"):
        link = ctx.prefix / "lib" / name
        if not link.exists():
            link.symlink_to(library.name)
    static = ctx.prefix / "lib" / "libopenblas.a"
    if static.exists():
        for name in ("libblas.a", "liblapack.a"):
            link = ctx.prefix / "lib" / name
            if not link.exists():
                link.symlink_to(static.name)


def build_gklib(ctx, package: Package) -> None:
    source = ctx.source(package)
    relax_karypis(source)
    build = ctx.build_root / package.name
    cmake_configure(
        ctx,
        source,
        build,
        [
            "-DSHARED=ON",
            "-DOPENMP=OFF",
            "-DGKLIB_BUILD_APPS=OFF",
            f"-DCMAKE_C_COMPILER={ctx.tool('gcc')}",
        ],
    )
    cmake_build_install(ctx, build)


def _karypis_rpath(ctx, source: Path) -> None:
    """Put the prefix lib directory in the shared library RPATH.

    The Karypis makefiles configure CMake without a chance to pass linker
    flags. A second configure, after ``make config`` has generated headers,
    records the RPATH before the actual compile.
    """
    if ctx.platform != "linux":
        return
    caches = list((source / "build").glob("CMakeCache.txt"))
    caches.extend((source / "build").glob("*/CMakeCache.txt"))
    flags = f"-Wl,-rpath,{ctx.prefix / 'lib'} -Wl,--disable-new-dtags"
    for cache in caches:
        ctx.run(
            [
                "cmake",
                str(source),
                "-B",
                str(cache.parent),
                f"-DCMAKE_SHARED_LINKER_FLAGS={flags}",
                f"-DCMAKE_INSTALL_RPATH={ctx.prefix / 'lib'}",
                "-DCMAKE_BUILD_WITH_INSTALL_RPATH=ON",
            ]
        )


def build_metis(ctx, package: Package) -> None:
    source = ctx.source(package)
    relax_karypis(source)
    ctx.run(
        [
            "make",
            "config",
            f"prefix={ctx.prefix}",
            f"gklib_path={ctx.prefix}",
            "shared=1",
            "openmp=0",
            f"cc={ctx.tool('gcc')}",
        ],
        cwd=source,
    )
    _karypis_rpath(ctx, source)
    ctx.run(["make", "-j", str(ctx.jobs), "install"], cwd=source)


def build_parmetis(ctx, package: Package) -> None:
    source = ctx.source(package)
    relax_karypis(source)
    ctx.run(
        [
            "make",
            "config",
            f"prefix={ctx.prefix}",
            f"gklib_path={ctx.prefix}",
            f"metis_path={ctx.prefix}",
            "shared=1",
            "openmp=0",
            f"cc={ctx.tool('mpicc')}",
        ],
        cwd=source,
    )
    _karypis_rpath(ctx, source)
    ctx.run(["make", "-j", str(ctx.jobs), "install"], cwd=source)


def build_scalapack(ctx, package: Package) -> None:
    source = ctx.source(package)
    build = ctx.build_root / package.name
    blas = _blas_library(ctx)
    cmake_configure(
        ctx,
        source,
        build,
        [
            f"-DCMAKE_C_COMPILER={ctx.tool('mpicc')}",
            f"-DCMAKE_CXX_COMPILER={ctx.tool('mpicxx')}",
            f"-DCMAKE_Fortran_COMPILER={ctx.tool('mpifort')}",
            f"-DBLAS_LIBRARIES={blas}",
            f"-DLAPACK_LIBRARIES={blas}",
            "-DBUILD_TESTING=OFF",
            "-DCMAKE_Fortran_FLAGS=-fallow-argument-mismatch",
        ],
    )
    cmake_build_install(ctx, build)


def _patch_hypre_ffs(source: Path) -> None:
    """Use the GCC builtin so consumers of the installed header compile.

    first_lsb_bit_indx calls ffs() with no declaration. GCC 14 treats that
    as an error. Forcing strings.h while building HYPRE does not help PETSc,
    which includes the installed header on its own command line.
    """
    header = source / "utilities" / "_hypre_utilities.h"
    text = header.read_text(encoding="utf-8")
    old = "   pos = ffs((hypre_int) x);"
    new = "   pos = __builtin_ffs((hypre_int) x);"
    if old not in text:
        if new in text:
            return
        raise SystemExit(f"HYPRE ffs() call not found in {header}")
    header.write_text(text.replace(old, new, 1), encoding="utf-8")


def build_hypre(ctx, package: Package) -> None:
    source = ctx.source(package) / "src"
    # The tarball ships a Makefile that cannot distclean until configure
    # has written config/Makefile.config.
    if (source / "config" / "Makefile.config").exists():
        ctx.run(["make", "distclean"], cwd=source, check=False)
    shared = "--enable-shared" if ctx.shared else "--disable-shared"
    # MSYS2's config.site sets build_alias from MSYSTEM_CHOST. When that
    # variable is empty, HYPRE's configure dies with
    # "invalid value of canonical host". PETSc works around the same error
    # by passing an explicit host. The MinGW triplet matches UCRT64/MINGW64.
    host_flags: list[str] = []
    extra: list[str] = []
    if ctx.platform == "msys2":
        triplet = "x86_64-w64-mingw32"
        host_flags = [f"--build={triplet}", f"--host={triplet}"]
        _patch_hypre_ffs(source)
        extra = ["CFLAGS=-O2", "CXXFLAGS=-O2"]
    ctx.run(
        [
            "./configure",
            *host_flags,
            f"--prefix={ctx.prefix}",
            f"--libdir={ctx.prefix / 'lib'}",
            "--disable-fortran",
            shared,
            f"CC={ctx.tool('mpicc')}",
            f"CXX={ctx.tool('mpicxx')}",
            *extra,
        ],
        cwd=source,
        link_rpath=ctx.shared,
    )
    ctx.run(["make", "-j", str(ctx.jobs)], cwd=source, link_rpath=ctx.shared)
    ctx.run(["make", "install"], cwd=source, link_rpath=ctx.shared)


def _msys2_openblas_include(ctx) -> Path:
    """MSYS2 installs OpenBLAS headers in include/openblas, not include/."""
    root = ctx.mingw
    nested = root / "include" / "openblas"
    if (nested / "openblas_config.h").is_file() or (nested / "cblas.h").is_file():
        return nested
    return nested


def _patch_mumps_openblas_includes(source: Path) -> None:
    """Teach the superbuild finder about include/openblas.

    FindLAPACK unsets LAPACK_INCLUDE_DIR and then searches only include/.
    A -D on the command line is not enough if that search overwrites it.
    """
    finder = source / "cmake" / "FindLAPACK.cmake"
    text = finder.read_text()
    old = (
        "find_path(LAPACK_INCLUDE_DIR\n"
        "NAMES openblas_config.h cblas-openblas.h\n"
        "DOC \"OpenBLAS include directory\"\n"
        ")"
    )
    new = (
        "find_path(LAPACK_INCLUDE_DIR\n"
        "NAMES openblas_config.h cblas-openblas.h\n"
        "PATH_SUFFIXES openblas\n"
        "DOC \"OpenBLAS include directory\"\n"
        ")"
    )
    if old in text:
        finder.write_text(text.replace(old, new, 1))


def build_mumps(ctx, package: Package) -> None:
    source = ctx.source(package)
    build = ctx.build_root / package.name
    # PORD only. PETSc is given METIS and ParMETIS itself. gemmt is off
    # because the probe is optional and fails closed on some OpenBLAS builds.
    lapack_include: list[str] = []
    fortran_flags = "-fallow-argument-mismatch"
    if ctx.platform == "msys2":
        # The superbuild's FindLAPACK looks for openblas_config.h directly
        # under include/. On UCRT64 that header is in include/openblas, so
        # the imported target is left with LAPACK_INCLUDE_DIR-NOTFOUND.
        _patch_mumps_openblas_includes(source)
        lapack_include = [f"-DLAPACK_INCLUDE_DIR={_msys2_openblas_include(ctx)}"]
        # gfortran rejects INCLUDE 'mpif.h' inside a module when the
        # declarations come from MS-MPI (dllimport visibility). The MSYS2
        # package builds the parallel library with the MPI module instead.
        fortran_flags += " -fallow-invalid-boz -DMUMPS_PREFER_MPI_MODULE"
    cmake_configure(
        ctx,
        source,
        build,
        [
            "-DMUMPS_parallel=ON",
            "-DMUMPS_BUILD_TESTING=OFF",
            "-Dscalapack=ON",
            "-Dmetis=OFF",
            "-Dparmetis=OFF",
            "-Dscotch=OFF",
            "-Dgemmt=OFF",
            "-Dopenmp=OFF",
            "-DLAPACK_VENDOR=OpenBLAS",
            *lapack_include,
            "-DBUILD_SINGLE=ON",
            "-DBUILD_DOUBLE=ON",
            "-DBUILD_COMPLEX=ON",
            "-DBUILD_COMPLEX16=ON",
            f"-DCMAKE_C_COMPILER={ctx.tool('mpicc')}",
            f"-DCMAKE_Fortran_COMPILER={ctx.tool('mpifort')}",
            f"-DCMAKE_Fortran_FLAGS={fortran_flags}",
            f"-DSCALAPACK_ROOT={ctx.dep_prefix('scalapack')}",
        ],
    )
    if ctx.platform == "msys2":
        _patch_mumps_msmpi_modules(source / "mumps" / "5.7.3")
    cmake_build_install(ctx, build)


def _patch_mumps_msmpi_modules(mumps_src: Path) -> None:
    """Use the MPI module inside the parallel analysis modules.

    MUMPS 5.7.3 INCLUDE's mpif.h at module scope. With MS-MPI that makes
    gfortran fail at END MODULE on dllimport visibility of MPI_IN_PLACE and
    the other predefined handles. This is the same edit as MSYS2's
    0004-mpi-module.patch, applied to the 5.7.3 sources the superbuild
    downloads during configure. The explicit MPI interfaces also reject
    the `(1)` array slices those calls used with mpif.h.
    """
    src = mumps_src / "src"
    if not src.is_dir():
        raise SystemExit(f"MUMPS sources were not downloaded into {mumps_src}")
    include = "      INCLUDE 'mpif.h'\n"
    use_mpi = (
        "#if defined(MUMPS_PREFER_MPI_MODULE)\n"
        "      USE MPI\n"
        "#else\n"
        "      INCLUDE 'mpif.h'\n"
        "#endif\n"
    )
    scatter_old = "CALL MPI_REDUCE_SCATTER ( SIPES(1,1), LENG(1), RDISPL(1),"
    scatter_new = "CALL MPI_REDUCE_SCATTER ( SIPES(1,1), LENG(1), RDISPL,"
    for name in ("sana_aux_par.F", "dana_aux_par.F", "cana_aux_par.F", "zana_aux_par.F"):
        path = src / name
        text = path.read_text()
        if include in text and "USE MPI" not in text:
            text = text.replace(include, use_mpi, 1)
        text = text.replace("RCVCNTS(1), FIRST(1)", "RCVCNTS, FIRST")
        text = text.replace(scatter_old, scatter_new)
        path.write_text(text)


def _configure_python() -> str:
    """PETSc and SLEPc refuse MinGW CPython and ask for MSYS Python."""
    if sys.platform == "win32":
        return "/usr/bin/python3"
    return sys.executable


def _petsc_common(ctx) -> list[str]:
    return [
        _configure_python(),
        "./configure",
        f"--prefix={ctx.prefix}",
        "--with-scalar-type=real",
        "--with-precision=double",
        "--with-debugging=0",
        "--with-fortran-bindings=0",
        "--with-shared-libraries=" + ("1" if ctx.shared else "0"),
        "--with-mpi=1",
        "--download-fblaslapack=0",
        "--with-x=0",
        "COPTFLAGS=-O2",
        "CXXOPTFLAGS=-O2",
        "FOPTFLAGS=-O2",
        f"--with-cc={ctx.tool('mpicc')}",
        f"--with-cxx={ctx.tool('mpicxx')}",
        f"--with-fc={ctx.tool('mpifort')}",
        f"--with-hypre-dir={ctx.prefix}",
        f"--with-mumps-dir={ctx.prefix}",
    ]


def build_petsc(ctx, package: Package) -> None:
    source = ctx.source(package)
    arch = source / "femem"
    ctx.rmtree(arch)
    if ctx.platform == "linux":
        command = _petsc_common(ctx) + [
            f"--with-blaslapack-dir={ctx.prefix}",
            f"--with-scalapack-dir={ctx.prefix}",
            "--with-metis=1",
            f"--with-metis-include={ctx.prefix / 'include'}",
            f"--with-metis-lib={_metis_link(ctx)}",
            "--with-parmetis=1",
            f"--with-parmetis-include={ctx.prefix / 'include'}",
            f"--with-parmetis-lib={_parmetis_link(ctx)}",
        ]
    else:
        mingw = ctx.mingw
        command = _petsc_common(ctx) + [
            "--with-windows-graphics=0",
            "--with-pthread=0",
            "--with-openmp=0",
            f"--with-blaslapack-lib={ctx.pc('--libs', 'openblas')}",
            f"--with-scalapack-lib={ctx.pc('--libs', 'scalapack')}",
            "--with-metis=1",
            f"--with-metis-include={mingw / 'include'}",
            f"--with-metis-lib={ctx.pc('--libs', 'metis')}",
            "--with-parmetis=1",
            f"--with-parmetis-include={mingw / 'include'}",
            f"--with-parmetis-lib={ctx.pc('--libs', 'parmetis')}",
        ]
    ctx.run(command, cwd=source, extra_env={"PETSC_DIR": str(source), "PETSC_ARCH": "femem"})
    ctx.run(
        ["make", "-j", str(ctx.jobs), "PETSC_DIR=" + str(source), "PETSC_ARCH=femem", "all"],
        cwd=source,
        extra_env={"PETSC_DIR": str(source), "PETSC_ARCH": "femem"},
    )
    ctx.run(
        ["make", "PETSC_DIR=" + str(source), "PETSC_ARCH=femem", "install"],
        cwd=source,
        extra_env={"PETSC_DIR": str(source), "PETSC_ARCH": "femem"},
    )


def build_slepc(ctx, package: Package) -> None:
    source = ctx.source(package)
    # Installed PETSc has no PETSC_ARCH. An inherited arch breaks configure.
    ctx.run(
        [_configure_python(), "./configure", f"--prefix={ctx.prefix}"],
        cwd=source,
        extra_env={"PETSC_DIR": str(ctx.prefix)},
        unset=("PETSC_ARCH",),
    )
    ctx.run(
        ["make", "all", "-j", str(ctx.jobs)],
        cwd=source,
        extra_env={"PETSC_DIR": str(ctx.prefix)},
        unset=("PETSC_ARCH",),
    )
    ctx.run(
        ["make", "install", f"SLEPC_DIR={source}", f"PETSC_DIR={ctx.prefix}"],
        cwd=source,
        extra_env={"PETSC_DIR": str(ctx.prefix)},
        unset=("PETSC_ARCH",),
    )


def build_yaml_cpp(ctx, package: Package) -> None:
    source = ctx.source(package)
    build = ctx.build_root / package.name
    cmake_configure(
        ctx,
        source,
        build,
        [
            "-DYAML_CPP_BUILD_TESTS=OFF",
            "-DYAML_CPP_BUILD_TOOLS=OFF",
            f"-DCMAKE_CXX_COMPILER={ctx.tool('g++')}",
        ],
    )
    cmake_build_install(ctx, build)


def build_googletest(ctx, package: Package) -> None:
    source = ctx.source(package)
    build = ctx.build_root / package.name
    # Static GoogleTest is linked into the test executables.
    cmake_configure(
        ctx,
        source,
        build,
        [
            "-DBUILD_SHARED_LIBS=OFF",
            "-DBUILD_GMOCK=ON",
            "-DINSTALL_GTEST=ON",
            "-Dgtest_build_tests=OFF",
            f"-DCMAKE_CXX_COMPILER={ctx.tool('g++')}",
        ],
    )
    cmake_build_install(ctx, build)


def _patch_mfem_c(source: Path) -> None:
    """MFEM 4.9 ships with the C language of its XSDK probe disabled.

    PETSc's config headers are parsed as C. The one-line switch is the same
    patch the previous install script applied.
    """
    cmake = source / "CMakeLists.txt"
    text = cmake.read_text()
    old = "set(XSDK_ENABLE_C OFF)"
    new = "set(XSDK_ENABLE_C ON)"
    if old in text:
        cmake.write_text(text.replace(old, new, 1))
    elif new not in text:
        raise SystemExit(f"MFEM CMakeLists.txt has no XSDK_ENABLE_C switch: {cmake}")


def _hypre_include(ctx) -> Path:
    for prefix in ctx.search_prefixes:
        for candidate in (prefix / "include" / "HYPRE.h", prefix / "include" / "hypre" / "HYPRE.h"):
            if candidate.exists():
                return candidate.parent
    raise SystemExit("HYPRE.h not found after the HYPRE install")


def build_mfem(ctx, package: Package) -> None:
    source = ctx.source(package)
    _patch_mfem_c(source)
    build = ctx.build_root / package.name
    hypre_include = _hypre_include(ctx)
    hypre_lib = ctx.lib("HYPRE")
    metis_lib = ctx.lib("metis")
    parmetis_lib = ctx.lib("parmetis")
    petsc_lib = ctx.lib("petsc")
    slepc_lib = ctx.lib("slepc")
    blas = _blas_library(ctx)
    gklib = ctx.try_lib("GKlib")
    metis_libs = str(metis_lib) if gklib is None else f"{metis_lib};{gklib}"
    cmake_configure(
        ctx,
        source,
        build,
        [
            "-DMFEM_USE_EXCEPTIONS=YES",
            "-DMFEM_USE_OPENMP=NO",
            "-DMFEM_USE_MPI=YES",
            "-DMFEM_USE_METIS=YES",
            "-DMFEM_USE_METIS_5=YES",
            "-DMFEM_USE_LAPACK=NO",
            "-DMFEM_USE_MUMPS=YES",
            "-DMFEM_USE_PETSC=YES",
            "-DMFEM_USE_SLEPC=YES",
            "-DMFEM_ENABLE_TESTING=OFF",
            "-DMFEM_ENABLE_EXAMPLES=OFF",
            "-DMFEM_ENABLE_MINIAPPS=OFF",
            f"-DCMAKE_C_COMPILER={ctx.tool('mpicc')}",
            f"-DCMAKE_CXX_COMPILER={ctx.tool('mpicxx')}",
            f"-DCMAKE_Fortran_COMPILER={ctx.tool('mpifort')}",
            f"-DHYPRE_DIR={hypre_lib.parent}",
            f"-DHYPRE_INCLUDE_DIRS={hypre_include}",
            f"-DHYPRE_LIBRARIES={hypre_lib}",
            f"-DMETIS_DIR={metis_lib.parent.parent}",
            f"-DMETIS_INCLUDE_DIRS={ctx.include('metis.h')}",
            f"-DMETIS_LIBRARIES={metis_libs}",
            f"-DParMETIS_DIR={parmetis_lib.parent.parent}",
            f"-DParMETIS_INCLUDE_DIRS={ctx.include('parmetis.h')}",
            f"-DParMETIS_LIBRARIES={parmetis_lib}",
            f"-DBLAS_LIBRARIES={blas}",
            f"-DScaLAPACK_DIR={ctx.dep_prefix('scalapack')}",
            "-DScaLAPACK_IMPORT_CONFIG=NOCONFIG",
            f"-DMUMPS_DIR={ctx.prefix}",
            f"-DPETSC_DIR={ctx.prefix}",
            "-DPETSC_ARCH=",
            f"-DPETSC_INCLUDE_DIRS={ctx.prefix / 'include'}",
            f"-DPETSC_LIBRARIES={petsc_lib}",
            "-DPETSC_EXECUTABLE_RUNS=ON",
            f"-DSLEPC_DIR={ctx.prefix}",
            f"-DSLEPC_INCLUDE_DIRS={ctx.prefix / 'include'}",
            f"-DSLEPC_LIBRARIES={slepc_lib}",
        ],
    )
    cmake_build_install(ctx, build)


BUILDERS = {
    "openmpi": build_openmpi,
    "openblas": build_openblas,
    "gklib": build_gklib,
    "metis": build_metis,
    "parmetis": build_parmetis,
    "scalapack": build_scalapack,
    "hypre": build_hypre,
    "mumps": build_mumps,
    "petsc": build_petsc,
    "slepc": build_slepc,
    "yaml-cpp": build_yaml_cpp,
    "googletest": build_googletest,
    "mfem": build_mfem,
}


def sentinels(name: str, shared: bool) -> tuple[str, ...]:
    """Glob patterns, relative to the prefix, that must exist after a build."""
    lib = "so" if shared else "a"
    patterns = {
        "openmpi": ("bin/mpicc", "lib/libmpi.so*"),
        "openblas": ("lib/libopenblas.so*",),
        "gklib": ("lib/libGKlib.so*", "include/GKlib.h"),
        "metis": ("lib/libmetis.so*", "include/metis.h"),
        "parmetis": ("lib/libparmetis.so*", "include/parmetis.h"),
        "scalapack": ("lib/libscalapack.so*",),
        "hypre": (f"lib/libHYPRE.{lib}*", "include/HYPRE.h"),
        "mumps": (f"lib/libdmumps.{lib}*", f"lib/libzmumps.{lib}*", "include/dmumps_c.h"),
        "petsc": (f"lib/libpetsc.{lib}*", "lib/pkgconfig/petsc.pc"),
        "slepc": (f"lib/libslepc.{lib}*", "lib/pkgconfig/slepc.pc"),
        "yaml-cpp": ("lib/cmake/yaml-cpp/*config.cmake",),
        "googletest": ("lib/cmake/GTest/GTestConfig.cmake",),
        "mfem": ("lib/cmake/mfem/MFEMConfig.cmake", f"lib/libmfem.{lib}*"),
    }
    return patterns[name]

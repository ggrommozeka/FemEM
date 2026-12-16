#!/usr/bin/env python3
"""Build FemEM's dependencies into one prefix.

Versions and configure options live in manifest.py. This runner downloads
the pinned sources, builds them in dependency order, and records a stamp
per library. Re-running skips libraries whose recipe has not changed.

    python3 extern/install.py
    python3 extern/install.py --prefix "$HOME/femem-deps"
    python3 extern/install.py --only petsc --rebuild

No environment variables are required. The prefix is the only output.
"""

from __future__ import annotations

import argparse
import hashlib
import inspect
import os
import shlex
import shutil
import subprocess
import sys
import tarfile
import time
import urllib.request
from pathlib import Path

from manifest import BUILDERS, PACKAGES, Package, sentinels


ROOT = Path(__file__).resolve().parent


class Context:
    def __init__(
        self,
        prefix: Path,
        platform: str,
        jobs: int,
        platform_packages: set[str],
    ) -> None:
        self.prefix = prefix
        self.platform = platform
        self.jobs = jobs
        self.platform_packages = platform_packages
        self.shared = platform == "linux"
        self.sources = ROOT / "sources"
        self.archives = ROOT / "archives"
        self.build_root = ROOT / "build"
        mingw = os.environ.get("MINGW_PREFIX", "")
        self.mingw = Path(mingw) if platform == "msys2" and mingw else None
        self.search_prefixes = [self.prefix]
        if self.mingw is not None:
            self.search_prefixes.append(self.mingw)

    def source(self, package: Package) -> Path:
        return self.sources / package.src

    def prefix_list(self) -> str:
        return ";".join(str(path) for path in self.search_prefixes)

    def dep_prefix(self, name: str) -> Path:
        """Prefix that holds ``name``.

        Libraries this platform builds live in the FemEM prefix. On MSYS2 the
        rest (OpenBLAS, METIS, ScaLAPACK, MS-MPI) come from pacman.
        """
        if self.platform == "msys2" and name not in self.platform_packages:
            if self.mingw is None:
                raise SystemExit("MINGW_PREFIX is not set. Run this from a UCRT64 or MINGW64 shell.")
            return self.mingw
        return self.prefix

    def rmtree(self, path: Path) -> None:
        if path.exists():
            shutil.rmtree(path)

    def environ(
        self,
        *,
        link_rpath: bool,
        extra: dict[str, str] | None,
        unset: tuple[str, ...],
    ) -> dict[str, str]:
        env = os.environ.copy()
        for key in unset:
            env.pop(key, None)
        bins = [str(path / "bin") for path in self.search_prefixes]
        env["PATH"] = os.pathsep.join([*bins, env.get("PATH", "")])
        pkg_dirs: list[str] = []
        for path in self.search_prefixes:
            for relative in ("lib/pkgconfig", "lib64/pkgconfig", "share/pkgconfig"):
                candidate = path / relative
                if candidate.is_dir():
                    pkg_dirs.append(str(candidate))
        path_sep = ":" if sys.platform == "win32" else os.pathsep
        if sys.platform == "win32":
            pkg_dirs = [self.to_posix(path) for path in pkg_dirs]
        if pkg_dirs:
            current = env.get("PKG_CONFIG_PATH", "")
            joined = path_sep.join(pkg_dirs)
            env["PKG_CONFIG_PATH"] = path_sep.join([joined, current]) if current else joined
        lib = self.to_posix(str(self.prefix / "lib")) if sys.platform == "win32" else str(self.prefix / "lib")
        env["LD_LIBRARY_PATH"] = lib + path_sep + env.get("LD_LIBRARY_PATH", "")
        if link_rpath and self.platform == "linux":
            flag = f"-Wl,-rpath,{lib} -Wl,--disable-new-dtags"
            env["LDFLAGS"] = (flag + " " + env.get("LDFLAGS", "")).strip()
        if extra:
            if sys.platform == "win32":
                extra = {key: self.to_posix(value) for key, value in extra.items()}
            env.update(extra)
        return env

    @staticmethod
    def _is_windows_path(value: str) -> bool:
        return len(value) >= 2 and value[0].isalpha() and value[1] == ":" or "\\" in value

    def to_posix(self, value: str) -> str:
        """MSYS paths for a native Windows Python. Linux paths are unchanged."""
        if sys.platform != "win32" or not self._is_windows_path(value):
            return value
        cygpath = shutil.which("cygpath")
        if cygpath:
            result = subprocess.run(
                [cygpath, "-u", value],
                check=False,
                capture_output=True,
                text=True,
            )
            if result.returncode == 0 and result.stdout.strip():
                return result.stdout.strip()
        return value.replace("\\", "/")

    def _posix_argument(self, part: str) -> str:
        if sys.platform != "win32" or "=" not in part:
            return self.to_posix(part)
        key, value = part.split("=", 1)
        if self._is_windows_path(value):
            return f"{key}={self.to_posix(value)}"
        return part

    def run(
        self,
        cmd: list[str],
        *,
        cwd: Path | None = None,
        extra_env: dict[str, str] | None = None,
        unset: tuple[str, ...] = (),
        link_rpath: bool = False,
        check: bool = True,
    ) -> int:
        argv = [str(part) for part in cmd]
        printable = " ".join(shlex.quote(part) for part in argv)
        print(f"  $ {printable}", flush=True)
        # UCRT64's python3 is MinGW CPython. CreateProcess cannot run a shell
        # script such as ./configure, so hand the command to bash.
        if sys.platform == "win32":
            bash = shutil.which("bash")
            if bash is None:
                raise SystemExit("bash was not found. Run this from an MSYS2 UCRT64 or MINGW64 shell.")
            # A login shell sources /etc/profile, which is what turns MSYSTEM
            # into a MinGW uname and MSYSTEM_CHOST. A plain bash -c stays in
            # the MSYS environment and HYPRE's config.sub then rejects the host.
            prefix_bin = shlex.quote(self.to_posix(str(self.prefix / "bin")))
            script = " ".join(shlex.quote(self._posix_argument(part)) for part in argv)
            argv = [bash, "-lc", f"export PATH={prefix_bin}:\"$PATH\"; {script}"]
        try:
            result = subprocess.run(
                argv,
                cwd=None if cwd is None else str(cwd),
                env=self.environ(link_rpath=link_rpath, extra=extra_env, unset=unset),
                check=False,
            )
        except OSError as error:
            raise SystemExit(f"Could not run {printable}: {error}") from error
        if check and result.returncode != 0:
            raise SystemExit(f"Command failed with exit code {result.returncode}: {printable}")
        return result.returncode

    def tool(self, name: str) -> str:
        suffixes = ("", ".exe") if sys.platform == "win32" else ("",)
        for path in self.search_prefixes:
            for suffix in suffixes:
                candidate = path / "bin" / f"{name}{suffix}"
                if candidate.is_file():
                    return str(candidate)
        found = shutil.which(name)
        if found:
            return found
        raise SystemExit(
            f"Required program {name!r} was not found.\n"
            "Linux: install build-essential, gfortran, cmake, ninja-build, and pkg-config.\n"
            "MSYS2: install ${MINGW_PACKAGE_PREFIX}-toolchain and "
            "${MINGW_PACKAGE_PREFIX}-msmpi so that mpicc, mpicxx, and mpifort exist."
        )

    def try_lib(self, stem: str) -> Path | None:
        exact = (
            f"lib{stem}.so",
            f"lib{stem}.dll.a",
            f"lib{stem}.a",
            f"{stem}.lib",
        )
        for path in self.search_prefixes:
            for folder in ("lib", "lib64"):
                directory = path / folder
                if not directory.is_dir():
                    continue
                for name in exact:
                    candidate = directory / name
                    if candidate.exists():
                        return candidate
                versioned = sorted(directory.glob(f"lib{stem}.so*"))
                if versioned:
                    return versioned[0]
        return None

    def lib(self, stem: str) -> Path:
        found = self.try_lib(stem)
        if found is None:
            raise SystemExit(f"Library {stem!r} not found under {self.search_prefixes}")
        return found

    def include(self, header: str) -> Path:
        for path in self.search_prefixes:
            for candidate in (
                path / "include" / header,
                path / "include" / "hypre" / header,
            ):
                if candidate.is_file():
                    return candidate.parent
        raise SystemExit(f"Header {header} not found under {self.search_prefixes}")

    def pc(self, flag: str, module: str) -> str:
        result = subprocess.run(
            ["pkg-config", flag, module],
            check=False,
            capture_output=True,
            text=True,
            env=self.environ(link_rpath=False, extra=None, unset=()),
        )
        if result.returncode != 0:
            raise SystemExit(
                f"pkg-config {flag} {module} failed.\n{result.stderr.strip()}\n"
                "On MSYS2 this module comes from a pacman package."
            )
        return result.stdout.strip()

    def require(self, package: Package) -> None:
        missing = [
            pattern
            for pattern in sentinels(package.name, self.shared)
            if not list(self.prefix.glob(pattern))
        ]
        if missing:
            raise SystemExit(
                f"{package.name} finished but these files are missing under {self.prefix}: {missing}"
            )

    def audit_shared(self, pattern: str) -> None:
        """Fail if a shared library's own RPATH cannot see its dependencies."""
        if self.platform != "linux":
            return
        matches = [path for path in self.prefix.glob(pattern) if path.is_file() and not path.is_symlink()]
        if not matches:
            matches = list(self.prefix.glob(pattern))
        if not matches:
            return
        library = matches[0]
        env = os.environ.copy()
        env.pop("LD_LIBRARY_PATH", None)
        result = subprocess.run(
            ["ldd", str(library)],
            check=False,
            capture_output=True,
            text=True,
            env=env,
        )
        missing = [line.strip() for line in result.stdout.splitlines() if "not found" in line]
        if missing:
            raise SystemExit(
                f"{library} does not find its dependencies without LD_LIBRARY_PATH:\n"
                + "\n".join(missing)
            )


def recipe_token(name: str) -> str:
    digest = hashlib.sha256(inspect.getsource(BUILDERS[name]).encode()).hexdigest()
    return digest[:16]


def stamp_path(prefix: Path, name: str) -> Path:
    return prefix / "share" / "femem-deps" / f"{name}.stamp"


def stamp_text(package: Package) -> str:
    return f"{package.version} {recipe_token(package.name)}\n"


def is_current(prefix: Path, package: Package) -> bool:
    path = stamp_path(prefix, package.name)
    return path.is_file() and path.read_text() == stamp_text(package)


def write_stamp(prefix: Path, package: Package) -> None:
    path = stamp_path(prefix, package.name)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(stamp_text(package))


def selected_packages(platform: str, only: list[str] | None) -> list[Package]:
    by_name = {package.name: package for package in PACKAGES}
    available = [package for package in PACKAGES if platform in package.platforms]
    available_names = {package.name for package in available}
    if only:
        unknown = [name for name in only if name not in by_name]
        if unknown:
            raise SystemExit(f"Unknown libraries: {', '.join(unknown)}. Known: {', '.join(by_name)}")
        wanted = set(only)
        # Pull dependencies that this platform actually builds.
        changed = True
        while changed:
            changed = False
            for name in list(wanted):
                for dep in by_name[name].deps:
                    if dep in available_names and dep not in wanted:
                        wanted.add(dep)
                        changed = True
        available = [package for package in available if package.name in wanted]
    return topo(available)


def topo(packages: list[Package]) -> list[Package]:
    by_name = {package.name: package for package in packages}
    seen: set[str] = set()
    order: list[Package] = []

    def visit(package: Package) -> None:
        if package.name in seen:
            return
        seen.add(package.name)
        for dep in package.deps:
            if dep in by_name:
                visit(by_name[dep])
        order.append(package)

    for package in packages:
        visit(package)
    return order


def download(package: Package, archives: Path) -> Path:
    archives.mkdir(parents=True, exist_ok=True)
    destination = archives / package.archive
    if destination.is_file() and hashlib.sha256(destination.read_bytes()).hexdigest() == package.sha256:
        return destination
    if destination.exists():
        destination.unlink()
    print(f"downloading {package.name} {package.version}", flush=True)
    urllib.request.urlretrieve(package.url, destination)
    digest = hashlib.sha256(destination.read_bytes()).hexdigest()
    if digest != package.sha256:
        destination.unlink()
        raise SystemExit(f"sha256 mismatch for {package.archive}: got {digest}, expected {package.sha256}")
    return destination


def extract(archive: Path, sources: Path, src_name: str) -> None:
    destination = sources / src_name
    if destination.exists():
        return
    print(f"extracting {archive.name}", flush=True)
    sources.mkdir(parents=True, exist_ok=True)
    with tarfile.open(archive) as tar:
        try:
            tar.extractall(sources, filter="data")
        except TypeError:
            tar.extractall(sources)
    if not destination.exists():
        raise SystemExit(f"Archive {archive.name} did not contain {src_name}")


def require_tools(platform: str) -> None:
    required = ["gcc", "g++", "gfortran", "cmake", "make", "ninja", "python3"]
    missing = [name for name in required if shutil.which(name) is None]
    if platform == "linux" and shutil.which("pkg-config") is None:
        missing.append("pkg-config")
    if missing:
        raise SystemExit(
            "Missing tools: "
            + ", ".join(missing)
            + "\nLinux: sudo apt-get install build-essential gfortran cmake ninja-build pkg-config python3 ca-certificates"
            + "\nMSYS2: run extern/msys2-setup.sh from a UCRT64 or MINGW64 shell."
            + " The toolchain group does not install gfortran; the script also installs gcc-fortran."
        )


def preflight_msys2(ctx: Context) -> None:
    if ctx.mingw is None:
        raise SystemExit(
            "MSYS2 builds must be run from a UCRT64 or MINGW64 shell "
            "(MINGW_PREFIX is set there). The plain MSYS shell and CLANG64 are not supported."
        )
    for name in ("mpicc", "mpicxx", "mpifort", "pkg-config"):
        ctx.tool(name)
    for module in ("openblas", "metis", "parmetis", "scalapack"):
        ctx.pc("--exists", module)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Build FemEM dependencies into one prefix.")
    parser.add_argument(
        "--prefix",
        type=Path,
        default=ROOT / "prefix",
        help="Install prefix (default: extern/prefix)",
    )
    parser.add_argument(
        "--platform",
        choices=("auto", "linux", "msys2"),
        default="auto",
        help="auto detects Linux, or MSYS2 when MSYSTEM is UCRT64 or MINGW64",
    )
    parser.add_argument("--only", help="Comma-separated libraries to build (dependencies included)")
    parser.add_argument("--jobs", type=int, default=os.cpu_count() or 1)
    parser.add_argument("--download-only", action="store_true")
    parser.add_argument("--list", action="store_true")
    parser.add_argument("--dry-run", action="store_true")
    parser.add_argument(
        "--rebuild",
        action="store_true",
        help="Ignore stamps and build again",
    )
    parser.add_argument(
        "--resume",
        action="store_true",
        help="Accepted for compatibility. Stamps are always consulted unless --rebuild is set.",
    )
    return parser.parse_args()


def detect_platform(requested: str) -> str:
    if requested != "auto":
        return requested
    msystem = os.environ.get("MSYSTEM", "")
    if msystem in {"UCRT64", "MINGW64"}:
        return "msys2"
    if msystem in {"MSYS", "CLANG64", "CLANGARM64"}:
        raise SystemExit(
            f"MSYSTEM={msystem} cannot build this stack. Open the UCRT64 or MINGW64 shell "
            "(MinGW-w64 GCC and MS-MPI). CLANG64 is not supported: Flang cannot use "
            "MS-MPI's MPI_IN_PLACE the way MUMPS needs."
        )
    if sys.platform.startswith("linux"):
        return "linux"
    raise SystemExit(f"Unsupported platform {sys.platform}. Use Linux, or MSYS2 UCRT64/MINGW64.")


def main() -> None:
    args = parse_args()
    if args.list:
        for package in PACKAGES:
            deps = f"  needs {', '.join(package.deps)}" if package.deps else ""
            where = ", ".join(package.platforms)
            print(f"{package.name:12} {package.version:16} [{where}]{deps}")
        return

    platform = detect_platform(args.platform)
    only = [part.strip() for part in args.only.split(",") if part.strip()] if args.only else None
    packages = selected_packages(platform, only)
    prefix = args.prefix.expanduser().resolve()

    print(f"platform {platform}")
    print(f"prefix   {prefix}")
    print("plan:")
    for index, package in enumerate(packages, 1):
        print(f"  {index:2}. {package.name} {package.version}")

    if args.dry_run:
        return

    require_tools(platform)
    prefix.mkdir(parents=True, exist_ok=True)
    probe = prefix / ".femem-write-test"
    try:
        probe.write_text("ok")
    except OSError as error:
        raise SystemExit(f"Cannot write to {prefix}: {error}") from error
    else:
        probe.unlink()

    for package in packages:
        download(package, ROOT / "archives")
        extract(ROOT / "archives" / package.archive, ROOT / "sources", package.src)
    if args.download_only:
        print("downloads complete")
        return

    ctx = Context(
        prefix=prefix,
        platform=platform,
        jobs=max(1, args.jobs),
        platform_packages={package.name for package in selected_packages(platform, None)},
    )
    if platform == "msys2":
        preflight_msys2(ctx)

    audits = {
        "openmpi": "lib/libmpi.so",
        "openblas": "lib/libopenblas.so",
        "metis": "lib/libmetis.so",
        "parmetis": "lib/libparmetis.so",
        "scalapack": "lib/libscalapack.so",
        "hypre": "lib/libHYPRE.so",
        "mumps": "lib/libdmumps.so",
        "petsc": "lib/libpetsc.so",
        "slepc": "lib/libslepc.so",
        "mfem": "lib/libmfem.so",
        "yaml-cpp": "lib/libyaml-cpp.so",
    }

    for package in packages:
        if not args.rebuild and is_current(prefix, package):
            print(f"skip {package.name} (already installed)", flush=True)
            continue
        print(f"\n=== {package.name} {package.version} ===", flush=True)
        started = time.time()
        builder = BUILDERS.get(package.name)
        if builder is None:
            raise SystemExit(f"No recipe for {package.name}")
        builder(ctx, package)
        ctx.require(package)
        if package.name in audits:
            ctx.audit_shared(audits[package.name])
        write_stamp(prefix, package)
        print(f"installed {package.name} in {time.time() - started:.0f}s", flush=True)

    preset = "msys2" if platform == "msys2" else "linux"
    print(f"\nDependencies are in {prefix}")
    print(f"Next: cmake --preset {preset} && cmake --build --preset {preset} && ctest --preset {preset}")


if __name__ == "__main__":
    try:
        main()
    except KeyboardInterrupt:
        raise SystemExit(130) from None

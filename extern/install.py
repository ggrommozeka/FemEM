#!/usr/bin/env python3
"""install.py — Orchestrator for building and installing all dependencies.

Calls individual install_*.sh scripts with correct prefixes and dependency
ordering. Replaces the former install_all.sh.

Usage:
    python3 install.py                          # install everything to /opt
    python3 install.py --prefix=/custom/opt     # custom prefix
    python3 install.py --only=openmpi,hypre     # install specific libraries
    python3 install.py --list                   # list available libraries
    python3 install.py --resume                 # skip already installed
"""

import argparse
import os
import subprocess
import sys
from pathlib import Path


# ───────────────────────────────────────────────────────────────
# Library registry: name -> (script, dependencies)
# ───────────────────────────────────────────────────────────────
LIBS = {
    "openmpi":    ("install_openmpi.sh",    []),
    "openblas":   ("install_openblas.sh",   []),
    "gklib":      ("install_gklib.sh",      []),
    "metis":      ("install_metis.sh",      ["gklib"]),
    "parmetis":   ("install_parmetis.sh",   ["metis", "openmpi", "gklib"]),
    "scalapack":  ("install_scalapack.sh",  ["openmpi", "openblas"]),
    "hypre":      ("install_hypre.sh",      ["openmpi"]),
    "mumps":      ("install_mumps.sh",      ["openmpi", "openblas", "scalapack"]),
    "petsc":      ("install_petsc.sh",      [
        "openmpi", "openblas", "scalapack", "hypre",
        "mumps", "metis", "gklib", "parmetis",
    ]),
    "slepc":      ("install_slepc.sh",      ["petsc"]),
    "mfem":       ("install_mfem.sh",       [
        "openmpi", "openblas", "hypre", "metis", "parmetis",
        "gklib", "scalapack", "mumps", "petsc", "slepc",
    ]),
    "googletest": ("install_googletest.sh", []),
}

# ───────────────────────────────────────────────────────────────
# Colors for terminal output
# ───────────────────────────────────────────────────────────────
RED = "\033[0;31m"
GREEN = "\033[0;32m"
YELLOW = "\033[1;33m"
CYAN = "\033[0;36m"
BOLD = "\033[1m"
RESET = "\033[0m"


def log(msg: str) -> None:
    print(f"{CYAN}[install]{RESET} {msg}")


def log_ok(msg: str) -> None:
    print(f"{GREEN}[  OK  ]{RESET} {msg}")


def log_warn(msg: str) -> None:
    print(f"{YELLOW}[ WARN ]{RESET} {msg}")


def log_err(msg: str) -> None:
    print(f"{RED}[ERROR ]{RESET} {msg}", file=sys.stderr)


def log_skip(msg: str) -> None:
    print(f"{YELLOW}[ SKIP ]{RESET} {msg}")


# ───────────────────────────────────────────────────────────────
# Dependency ordering (topological sort)
# ───────────────────────────────────────────────────────────────
def topo_sort(names: list[str]) -> list[str]:
    """Return libraries in build order respecting dependencies."""
    visited: set[str] = set()
    order: list[str] = []

    def visit(name: str) -> None:
        if name in visited:
            return
        visited.add(name)
        for dep in LIBS[name][1]:
            if dep in set(names):
                visit(dep)
        order.append(name)

    for name in names:
        visit(name)

    return order


# ───────────────────────────────────────────────────────────────
# Prefix helpers
# ───────────────────────────────────────────────────────────────
def lib_prefix(base: Path, name: str) -> Path:
    return base / name


def is_installed(prefix: Path) -> bool:
    """Check if a library is installed by looking for shared objects."""
    lib_dir = prefix / "lib"
    lib64_dir = prefix / "lib64"
    for d in (lib_dir, lib64_dir):
        if d.is_dir() and any(d.glob("lib*.so*")):
            return True
    return False


def build_args(name: str, base: Path, all_deps: dict[str, Path]) -> list[str]:
    """Build the CLI arguments for an install_*.sh script."""
    args = [f"--prefix={lib_prefix(base, name)}"]

    # Map dependency name to --xxx-prefix= argument name
    dep_arg_names = {
        "openmpi":   "openmpi-prefix",
        "openblas":  "openblas-prefix",
        "gklib":     "gklib-prefix",
        "metis":     "metis-prefix",
        "parmetis":  "parmetis-prefix",
        "scalapack": "scalapack-prefix",
        "hypre":     "hypre-prefix",
        "mumps":     "mumps-prefix",
        "petsc":     "petsc-prefix",
        "slepc":     "slepc-prefix",
    }

    for dep in LIBS[name][1]:
        if dep in all_deps:
            arg_name = dep_arg_names.get(dep, f"{dep}-prefix")
            args.append(f"--{arg_name}={all_deps[dep]}")

    return args


# ───────────────────────────────────────────────────────────────
# Sudo handling
# ───────────────────────────────────────────────────────────────
def prefix_needs_sudo(prefix: Path) -> bool:
    """Check if installing to prefix requires sudo."""
    if os.getuid() == 0:
        return False

    # Walk up to find an existing ancestor and check ownership
    check = prefix.resolve() if prefix.exists() else prefix
    while not check.exists():
        check = check.parent

    try:
        return os.stat(check).st_uid != os.getuid()
    except OSError:
        return True


def ensure_sudo(prefix: Path) -> None:
    """Verify root access when prefix requires it."""
    if not prefix_needs_sudo(prefix):
        log(f"Prefix {prefix} is user-writable — sudo not needed")
        return

    if os.getuid() == 0:
        return

    log_err(f"Installing to {prefix} requires root.")
    print()
    print(f"  Re-run with:")
    print()
    print(f"    sudo python3 {Path(__file__).resolve()} --prefix={prefix}")
    print()
    sys.exit(1)


# ───────────────────────────────────────────────────────────────
# Run a single install script
# ───────────────────────────────────────────────────────────────
def run_install(
    script_path: Path,
    args: list[str],
    need_sudo: bool,
    prefix: Path | None = None,
) -> bool:
    """Run an install_*.sh script. Returns True on success."""
    cmd = ["bash", str(script_path)] + args
    log(f"Running: {' '.join(cmd)}")

    env = os.environ.copy()
    if not need_sudo:
        env["SUDO"] = ""

    try:
        result = subprocess.run(
            cmd,
            cwd=script_path.parent,
            env=env,
            check=False,
        )
        if result.returncode != 0:
            if prefix and is_installed(prefix):
                log_warn(
                    f"{script_path.name} exited with code {result.returncode}, "
                    f"but {prefix} appears installed — continuing"
                )
                return True
            log_err(
                f"Script failed with exit code {result.returncode}: "
                f"{script_path.name}"
            )
            return False
        return True
    except KeyboardInterrupt:
        log_err("Interrupted by user")
        sys.exit(130)


# ───────────────────────────────────────────────────────────────
# Main
# ───────────────────────────────────────────────────────────────
def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Build and install MFEM dependencies.",
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument(
        "--prefix",
        type=Path,
        default=Path("/opt"),
        help="Installation prefix (default: /opt)",
    )
    parser.add_argument(
        "--only",
        type=str,
        default=None,
        help="Comma-separated list of libraries to install",
    )
    parser.add_argument(
        "--list",
        action="store_true",
        help="List available libraries and exit",
    )
    parser.add_argument(
        "--resume",
        action="store_true",
        help="Skip libraries that appear already installed",
    )
    parser.add_argument(
        "--skip-download",
        action="store_true",
        help="Skip the download check",
    )
    parser.add_argument(
        "--dry-run",
        action="store_true",
        help="Show what would be installed without building",
    )
    return parser.parse_args()


def main() -> None:
    args = parse_args()

    if args.list:
        print(f"{BOLD}Available libraries:{RESET}")
        for name, (script, deps) in LIBS.items():
            dep_str = f" (requires: {', '.join(deps)})" if deps else ""
            print(f"  {name:15s}  {script}{dep_str}")
        return

    # Determine which libraries to install
    if args.only:
        requested = [s.strip() for s in args.only.split(",")]
        for name in requested:
            if name not in LIBS:
                log_err(f"Unknown library: {name}")
                log(f"Available: {', '.join(LIBS.keys())}")
                sys.exit(1)
    else:
        requested = list(LIBS.keys())

    # Build order
    build_order = topo_sort(requested)

    # Compute all dependency prefixes for argument passing
    all_dep_prefixes: dict[str, Path] = {}
    for name in build_order:
        all_dep_prefixes[name] = lib_prefix(args.prefix, name)

    # Print plan
    print(f"\n{BOLD}Build plan:{RESET}  prefix = {args.prefix}\n")
    for i, name in enumerate(build_order, 1):
        deps = LIBS[name][1]
        dep_str = f"  (deps: {', '.join(deps)})" if deps else ""
        prefix = lib_prefix(args.prefix, name)
        print(f"  {i:2d}. {name:15s} -> {prefix}{dep_str}")
    print()

    if args.dry_run:
        print("Dry run — nothing built.")
        return

    # Check sudo
    need_sudo = prefix_needs_sudo(args.prefix)
    ensure_sudo(args.prefix)

    # Check sources
    script_dir = Path(__file__).resolve().parent
    sources_dir = script_dir / "sources"
    if not args.skip_download and not sources_dir.is_dir():
        log_warn(f"Sources directory not found: {sources_dir}")
        log("Running download.sh first...")
        download_script = script_dir / "download.sh"
        if not download_script.exists():
            log_err(f"download.sh not found: {download_script}")
            sys.exit(1)
        if not run_install(download_script, [], need_sudo):
            log_err("download.sh failed")
            sys.exit(1)

    # Install
    succeeded: list[str] = []
    failed: list[str] = []

    for name in build_order:
        script_name, _ = LIBS[name]
        script_path = script_dir / script_name
        prefix = lib_prefix(args.prefix, name)

        if args.resume and is_installed(prefix):
            log_skip(f"{name} already installed at {prefix}")
            succeeded.append(name)
            continue

        print(f"\n{'=' * 60}")
        print(f"{BOLD}  [{name}]{RESET}  ->  {prefix}")
        print(f"{'=' * 60}\n")

        cmd_args = build_args(name, args.prefix, all_dep_prefixes)

        if run_install(script_path, cmd_args, need_sudo, prefix):
            log_ok(f"{name} installed to {prefix}")
            succeeded.append(name)
        else:
            log_err(f"{name} FAILED")
            failed.append(name)
            # Stop on first failure
            break

    # Summary
    print(f"\n{'=' * 60}")
    print(f"{BOLD}Summary{RESET}")
    print(f"{'=' * 60}")

    if succeeded:
        print(f"{GREEN}  Succeeded:{RESET} {', '.join(succeeded)}")
    if failed:
        print(f"{RED}  Failed:{RESET}    {', '.join(failed)}")
        print(f"\nRe-run with --resume to skip already installed libraries.")
        sys.exit(1)

    print(f"\n{GREEN}All libraries installed successfully.{RESET}")


if __name__ == "__main__":
    main()

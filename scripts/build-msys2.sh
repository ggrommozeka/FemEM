#!/usr/bin/env bash
# Build FemEM from an MSYS2 UCRT64 or MINGW64 shell.
#
#   scripts/build-msys2.sh
#   ctest --preset msys2 --output-on-failure
#
# Pacman supplies the toolchain and the libraries it builds in a usable form.
# extern/install.py builds HYPRE, MUMPS, real PETSc, SLEPc, and MFEM into
# extern/prefix. Re-running skips a dependency whose stamp still matches.
# msmpi.dll is not in the pacman package; this script installs the Microsoft
# MPI SDK and its nested runtime when it can, and otherwise prints the
# elevated commands to run.

set -euo pipefail

root="$(cd "$(dirname "$0")/.." && pwd)"
cd "$root"

jobs="$(nproc 2>/dev/null || echo 2)"
skip_system=0
skip_deps=0
clean=0
run_tests=0

msmpi_url="https://github.com/microsoft/Microsoft-MPI/releases/download/v10.1.1/msmpisetup.exe"

usage() {
    cat <<EOF
Usage: scripts/build-msys2.sh [options]

From an MSYS2 UCRT64 or MINGW64 shell: install pacman packages, install the
Microsoft MPI runtime that provides msmpi.dll, build dependencies into
extern/prefix, then configure and build FemEM with the msys2 preset.

Options:
  --jobs N                 Parallel jobs for dependencies and FemEM (default: nproc)
  --skip-system-packages   Do not run pacman or the Microsoft MPI installer
  --skip-deps              Do not run extern/install.py
  --clean                  Delete build/msys2 before configuring
  --test                   Run ctest --preset msys2 after the build
  -h, --help               Show this help
EOF
}

msmpi_help() {
    cat >&2 <<EOF
msmpi.dll was not found. Pacman's msmpi package ships the import library
and libmsmpifec.dll only. The DLL comes from the Microsoft MPI runtime.

From an elevated PowerShell (Run as administrator):

  \$setup = "\$env:TEMP\\msmpisetup.exe"
  Invoke-WebRequest -Uri "${msmpi_url}" -OutFile \$setup
  Start-Process \$setup -ArgumentList "-unattend","-full","-installroot","C:\\MicrosoftMPI" -Wait
  Start-Process "C:\\MicrosoftMPI\\Redist\\MSMpiSetup.exe" -ArgumentList "-unattend" -Wait

The second installer is the one that writes msmpi.dll. Then re-run:

  scripts/build-msys2.sh

If msmpi.dll is already installed and you only want to skip pacman, pass
--skip-system-packages.
EOF
}

msmpi_found() {
    local candidate
    for candidate in \
        "/c/MicrosoftMPI/Bin/msmpi.dll" \
        "/c/Program Files/Microsoft MPI/Bin/msmpi.dll" \
        "/c/Program Files (x86)/Microsoft MPI/Bin/msmpi.dll" \
        "/c/Windows/System32/msmpi.dll"
    do
        if [[ -f "$candidate" ]]; then
            echo "$candidate"
            return 0
        fi
    done
    return 1
}

install_msmpi() {
    local existing admin ps win_ps1
    if existing="$(msmpi_found)"; then
        echo "Microsoft MPI runtime already present: ${existing}"
        return 0
    fi
    ps="$(command -v powershell.exe || true)"
    if [[ -z "$ps" ]]; then
        ps="/c/Windows/System32/WindowsPowerShell/v1.0/powershell.exe"
    fi
    if [[ ! -f "$ps" ]]; then
        echo "powershell.exe is not available, so this script cannot launch the MPI installer." >&2
        msmpi_help
        exit 1
    fi
    admin="$("$ps" -NoProfile -Command 'if (([Security.Principal.WindowsPrincipal][Security.Principal.WindowsIdentity]::GetCurrent()).IsInRole([Security.Principal.WindowsBuiltInRole]::Administrator)) { "yes" } else { "no" }' | tr -d '\r')"
    if [[ "$admin" != "yes" ]]; then
        echo "The Microsoft MPI installer needs an elevated shell, and this one is not." >&2
        msmpi_help
        exit 1
    fi
    echo "Installing Microsoft MPI 10.1.1 (SDK, then the nested runtime)..."
    cat > /tmp/femem-msmpi.ps1 << EOF
\$ErrorActionPreference = 'Stop'
\$candidates = @(
  'C:\\MicrosoftMPI\\Bin\\msmpi.dll',
  'C:\\Program Files\\Microsoft MPI\\Bin\\msmpi.dll',
  'C:\\Windows\\System32\\msmpi.dll'
)
function Find-Msmpi {
  foreach (\$c in \$candidates) { if (Test-Path \$c) { return \$c } }
  return \$null
}
\$found = Find-Msmpi
if (\$found) { Write-Host "msmpi.dll at \$found"; exit 0 }
\$setup = Join-Path \$env:TEMP 'msmpisetup.exe'
\$log = Join-Path \$env:TEMP 'msmpi-install.log'
if (-not (Test-Path 'C:\\MicrosoftMPI\\Redist\\MSMpiSetup.exe')) {
  Invoke-WebRequest -Uri '${msmpi_url}' -OutFile \$setup
  \$sdk = Start-Process -FilePath \$setup -ArgumentList @(
    '-unattend','-full','-installroot','C:\\MicrosoftMPI','-log',\$log,'-verbose'
  ) -Wait -PassThru
  Write-Host "sdk exit \$(\$sdk.ExitCode)"
}
\$redist = 'C:\\MicrosoftMPI\\Redist\\MSMpiSetup.exe'
\$rlog = Join-Path \$env:TEMP 'msmpi-redist.log'
if (Test-Path \$redist) {
  \$red = Start-Process -FilePath \$redist -ArgumentList @('-unattend','-log',\$rlog,'-verbose') -Wait -PassThru
  Write-Host "redist exit \$(\$red.ExitCode)"
} else {
  Write-Host 'Nested runtime installer was not created at C:\\MicrosoftMPI\\Redist\\MSMpiSetup.exe'
}
\$deadline = (Get-Date).AddMinutes(2)
do {
  \$found = Find-Msmpi
  if (\$found) { break }
  Start-Sleep -Seconds 2
} while ((Get-Date) -lt \$deadline)
if (-not \$found) {
  foreach (\$item in @(\$log, \$rlog)) {
    if (Test-Path \$item) { Write-Host "---- \$item"; Get-Content \$item -Tail 40 }
  }
  if (Test-Path 'C:\\MicrosoftMPI') {
    Get-ChildItem 'C:\\MicrosoftMPI' -Recurse -ErrorAction SilentlyContinue | Select-Object -ExpandProperty FullName
  }
  exit 1
}
Write-Host "msmpi.dll at \$found"
exit 0
EOF
    win_ps1="$(cygpath -w /tmp/femem-msmpi.ps1)"
    if ! "$ps" -NoProfile -ExecutionPolicy Bypass -File "$win_ps1"; then
        echo "The Microsoft MPI installer did not leave msmpi.dll in place." >&2
        msmpi_help
        exit 1
    fi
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

if [[ "${MSYSTEM:-}" != "UCRT64" && "${MSYSTEM:-}" != "MINGW64" ]]; then
    echo "Open the MSYS2 UCRT64 or MINGW64 shell first (this is ${MSYSTEM:-not MSYS2})." >&2
    echo "CLANG64 is not supported: Flang cannot use MS-MPI MPI_IN_PLACE the way MUMPS needs." >&2
    exit 1
fi

if [[ "$clean" -eq 1 ]]; then
    echo "Removing ${root}/build/msys2"
    rm -rf "${root}/build/msys2"
fi

if [[ "$skip_system" -eq 0 ]]; then
    prefix="${MINGW_PACKAGE_PREFIX:?MINGW_PACKAGE_PREFIX is not set. Open a UCRT64 or MINGW64 shell.}"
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
            echo "MUMPS and PETSc need the Fortran MPI wrapper from ${prefix}-msmpi." >&2
            exit 1
        fi
    done
    install_msmpi
elif ! msmpi_found >/dev/null; then
    echo "msmpi.dll is not installed. Tests will not start until the Microsoft MPI runtime is present." >&2
    msmpi_help
    if [[ "$run_tests" -eq 1 ]]; then
        exit 1
    fi
fi

if [[ "$skip_deps" -eq 0 ]]; then
    python3 "${root}/extern/install.py" --platform msys2 --prefix "${root}/extern/prefix" --jobs "$jobs"
elif [[ ! -d "${root}/extern/prefix/lib" ]]; then
    echo "extern/prefix has no libraries. Re-run without --skip-deps." >&2
    exit 1
fi

cmake --preset msys2
cmake --build --preset msys2 --parallel "$jobs"

if [[ "$run_tests" -eq 1 ]]; then
    ctest --preset msys2 --output-on-failure
else
    echo
    echo "FemEM is built. Run the tests with:"
    echo "  ctest --preset msys2 --output-on-failure"
    echo "or: scripts/build-msys2.sh --skip-system-packages --skip-deps --test"
fi

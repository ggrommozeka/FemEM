# FemEM

FemEM is a finite-element electromagnetics solver. One command builds it, including dependencies.

The frequency-domain solver is being split into layers so a later time-domain run and a local LLG coupling can be added without a second redesign. The implementation contract for that work is [docs/agent-guide/README.md](docs/agent-guide/README.md) (Russian). It is documentation only: time stepping and LLG are specified there as extension points, not as code in this tree.

## Linux (Debian or Ubuntu)

```bash
scripts/build-linux.sh
ctest --preset linux --output-on-failure
```

`scripts/build-linux.sh --test` runs the tests in the same command. It uses `sudo` for `apt-get` when you are not root. On a machine without sudo, install the compilers yourself and pass `--skip-system-packages`.

## MSYS2 (UCRT64 or MINGW64)

Open a UCRT64 or MINGW64 shell, not the plain MSYS shell and not CLANG64.

```bash
scripts/build-msys2.sh
ctest --preset msys2 --output-on-failure
```

`scripts/build-msys2.sh --test` runs the tests in the same command. Pacman does not ship `msmpi.dll`. The script installs the Microsoft MPI runtime when the shell is elevated, and otherwise prints the administrator commands to run.

## Options

Both scripts accept `--jobs N`, `--skip-system-packages`, `--skip-deps`, `--clean`, `--test`, and `--help`. A second run skips dependencies whose recipe stamp has not changed. `--clean` deletes only the FemEM build directory (`build/linux` or `build/msys2`); delete `extern/prefix` yourself to rebuild dependencies from scratch.

Package lists, versions, and the reason PETSc stays real are in [INSTALL.md](INSTALL.md).

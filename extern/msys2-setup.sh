#!/usr/bin/env bash
# Compatibility wrapper. The one-command build is scripts/build-msys2.sh.
set -euo pipefail
root="$(cd "$(dirname "$0")/.." && pwd)"
echo "extern/msys2-setup.sh now runs scripts/build-msys2.sh." >&2
exec "${root}/scripts/build-msys2.sh" "$@"

#!/usr/bin/env bash
# Build googletest into the shared prefix. Options live in manifest.py.
set -euo pipefail
cd "$(dirname "$0")"
exec python3 ./install.py --only=googletest "$@"

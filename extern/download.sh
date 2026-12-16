#!/usr/bin/env bash
# Download the pinned sources. Building is extern/install.py.
set -euo pipefail
cd "$(dirname "$0")"
exec python3 ./install.py --download-only "$@"

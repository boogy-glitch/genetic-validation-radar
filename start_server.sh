#!/bin/bash
# Genetic Validation Radar — start the interactive web server.
# Usage:  bash start_server.sh [port]
#
# Dashboard: http://localhost:8788/
# Drug search bar is at the top of the dashboard.
# POST /api/refresh  to trigger a new data run.
set -uo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PY="${RADAR_PY:-/Applications/Xcode.app/Contents/Developer/Library/Frameworks/Python3.framework/Versions/3.9/Resources/Python.app/Contents/MacOS/Python}"
[ -x "$PY" ] || PY="python3"

export RADAR_PY="$PY"
export RADAR_PORT="${1:-8788}"

cd "$ROOT"
"$PY" server.py

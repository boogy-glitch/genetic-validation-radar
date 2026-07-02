#!/bin/bash
# Genetic Validation Radar — daily run: refresh the data feed, then render the report.
set -uo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PY="${RADAR_PY:-/Applications/Xcode.app/Contents/Developer/Library/Frameworks/Python3.framework/Versions/3.9/Resources/Python.app/Contents/MacOS/Python}"
[ -x "$PY" ] || PY="python3"

cd "$ROOT"
"$PY" radar.py  || { echo "radar.py failed" >&2; exit 1; }
"$PY" report.py || { echo "report.py failed" >&2; exit 1; }
echo "Report: $ROOT/data/report-latest.html"

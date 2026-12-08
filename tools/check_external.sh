#!/usr/bin/env bash
# Recompute the README's numbers with outside tools (tools/check_external.py)
# in a throwaway virtual environment. Needs python3 with venv and network
# access to PyPI. coord-convert is installed without its dependencies: only
# its pure-Python formulas are used, and its own CLI pulls in GDAL (fiona).
#
#   bash tools/check_external.sh
set -eu
cd "$(dirname "$0")/.."
VENV=$(mktemp -d)
trap 'rm -rf "$VENV"' EXIT
python3 -m venv "$VENV"
"$VENV/bin/pip" install --quiet --disable-pip-version-check \
  pyproj geographiclib mgrs 'pygeomag>=1.1'
"$VENV/bin/pip" install --quiet --disable-pip-version-check --no-deps coord-convert
"$VENV/bin/python" tools/check_external.py

#!/bin/bash
# Reference solution: installs the program at /app/od.py.
set -euo pipefail
APP_DIR="${APP_DIR:-/app}"
cp "$(dirname "$0")/od.py" "$APP_DIR/od.py"

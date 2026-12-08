#!/bin/bash
set -euo pipefail
here="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)"
cd "$here"
exec 9>.launcher-lock
flock -n 9
if [[ ! -s 36.json ]]; then ./reproduce.sh 36; fi
if [[ ! -s 72.json ]]; then ./reproduce.sh 72; fi
./reproduce.sh reduce
sha256sum 36.json 72.json gradient-comparison.json *.png *.svg run.py analyze.py plot.py test.py reproduce.sh >SHA256SUMS

#!/bin/bash
set -euo pipefail
here="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)"
cd "${SPIN_TEXTURES_ROOT:-$here/../../../..}"
export PYTHONPATH=".:$PWD/research/skyrmion-dynamics:${SPIRIT_PYTHON_PATH:-$PWD/../spirit-gate-deps}" OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
export MPLCONFIGDIR="$here/.mplcache" XDG_CACHE_HOME="$here/.cache"
mkdir -p "$MPLCONFIGDIR" "$XDG_CACHE_HOME"
if [[ ! -s "$here/local-audit.json" ]]; then python "$here/local_audit.py"; fi
if [[ -s "$here/72.json" ]]; then
  python "$here/local_report.py" "$here" | tee "$here/audit-summary.log"
  python "$here/local_plot.py" "$here"
fi

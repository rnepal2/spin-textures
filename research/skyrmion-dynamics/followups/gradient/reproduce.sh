#!/bin/bash
set -euo pipefail
here="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)"
cd "${SPIN_TEXTURES_ROOT:-$here/../../../..}"
export PYTHONPATH=".:$PWD/research/skyrmion-dynamics:${SPIRIT_PYTHON_PATH:-$PWD/../spirit-gate-deps}" OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
case "${1:-all}" in
  all|36|72|reduce|test) mode="${1:-all}";;
  *) echo 'Use all, 36, 72, reduce or test' >&2; exit 2;;
esac
if [[ "$mode" == all || "$mode" == test ]]; then python research/skyrmion-dynamics/gradient_tests.py; python "$here/test.py"; fi
if [[ "$mode" == all || "$mode" == 36 ]]; then
  python "$here/run.py" "$here/36.json" --size 36 --periods 36 --seeds 20 --refine 4 --workers 2 >"$here/36.log" 2>&1
fi
if [[ "$mode" == all || "$mode" == 72 ]]; then
  python "$here/run.py" "$here/72.json" --size 72 --periods 36 72 --seeds 16 --workers "${GRADIENT_WORKERS_72:-3}" >"$here/72.log" 2>&1
fi
if [[ "$mode" == all || "$mode" == reduce ]]; then
  export MPLCONFIGDIR="$here/.mplcache" XDG_CACHE_HOME="$here/.cache"
  mkdir -p "$MPLCONFIGDIR" "$XDG_CACHE_HOME"
  python "$here/analyze.py" "$here" | tee "$here/analysis.log"
  python "$here/plot.py" "$here"
fi

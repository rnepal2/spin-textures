#!/usr/bin/env bash
set -euo pipefail
here="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)"
cd "${SPIN_TEXTURES_ROOT:-$here/../../../..}"
export PYTHONPATH=".:$PWD/research/skyrmion-dynamics:${SPIRIT_PYTHON_PATH:-$PWD/../spirit-gate-deps}"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
mkdir -p "${THERMAL_OUTPUT_DIR:-$here/output}"
out="$(cd "${THERMAL_OUTPUT_DIR:-$here/output}" && pwd)"
exec 8>"$out/writer.lock"
flock -n 8 || { echo "Checkpoint already has an active writer."; exit 0; }
python "$here/run.py" --out "$out" --workers "${THERMAL_WORKERS:-6}"
python "$here/analyze.py" --dir "$out"
MPLCONFIGDIR="$out/mpl" python "$here/plot.py" --dir "$out"

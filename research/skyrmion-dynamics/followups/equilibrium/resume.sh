#!/usr/bin/env bash
set -euo pipefail
D="$(cd "$(dirname "$0")" && pwd)"
R="${SPIN_PHASE_SOURCE:-$D/../..}"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 R D
mkdir -p "$D/runs"
run='h=$1;k=$2;b=$3; n="$D/runs/h_${h}_${k}_${b}"; test -s "$n.json" && exit 0; python "$R/flight_phase_affine.py" "$n.json" --model rashba --kind "$k" --a 1.5 --h "$h" --bias "$b" > "$n.log" 2>&1'
case "${1:-primary}" in
 primary)
 for h in 1.40 1.35 1.45 1.25 1.55; do for k in SC SkX; do for b in -.55 -1.35; do echo "$h $k $b"; done; done; done | xargs -P2 -n3 bash -c "$run" _ ;;
 one)
 python "$D/test_one_dim.py"
 python "$D/one_dim.py" "$D/one_dim_guarded.json" ;;
 super)
 for k in SC SkX; do
  n="$D/runs/super_1.40_${k}"
  if ! test -s "$n.json"; then
    python "$R/flight_phase_affine.py" "$n.json" --model rashba --kind "$k" --a 1.5 --h 1.4 --bias -.55 --orientation 30 --repeats 2 --noise .012 --ns 49 65 81 > "$n.log" 2>&1
  fi
 done ;;
 *) exit 2;;
esac
# Optional higher-grid and oversampling commands (run only when cores are available):
# OPENBLAS_NUM_THREADS=1 python "$D/extend.py" "$D/runs/refine_1.40_SkX.json" --orientation 30
# OPENBLAS_NUM_THREADS=1 python "$D/dealiased.py" "$D/dealias-SkX25.json" --kind SkX
# Repeat with --grid 33 and/or --seed 52161; inspect quadrature convergence before classifying.
# Confirm final packing and redraw figures:
# OPENBLAS_NUM_THREADS=1 python "$D/extend.py" "$D/runs/refine_1.40_square_from_hex.json" --start "$D/dealias-SkX25.npz" --noise 0 --grids 49 65 --orientation 30
# OPENBLAS_NUM_THREADS=1 python "$D/supercell.py" "$D/runs/square_x2.json" --structure x2
# OPENBLAS_NUM_THREADS=1 python "$D/summarize.py"
# for theme in dark light; do python "$D/plot.py" --theme "$theme"; python "$D/texture.py" --theme "$theme"; done
# Strict doubled-x continuation and evidence bundle:
# OPENBLAS_NUM_THREADS=1 python "$D/extend.py" "$D/runs/square_x2_fine.json" --kind SC --repeat 2 --start "$D/runs/square_x2.npz" --noise 0 --grids 81 97
# OPENBLAS_NUM_THREADS=1 python "$D/polish.py"
# OPENBLAS_NUM_THREADS=1 python "$D/verify.py"
# OPENBLAS_NUM_THREADS=1 python "$D/bundle.py"

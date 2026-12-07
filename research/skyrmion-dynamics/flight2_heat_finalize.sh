#!/usr/bin/env bash
# Renderer for a frozen balanced JSON. It never reads the live checkpoint.
set -euo pipefail
dataset="${1:?analysis JSON}"
target="${2:?visual export directory}"
mkdir -p "$target"/{dark,light,mpl}
export MPLCONFIGDIR="$target/mpl" XDG_CACHE_HOME="${XDG_CACHE_HOME:-/tmp}"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python flight2_heat_audit.py "$dataset" --output "$target/map-audit.json"
python flight2_heat_summary.py "$dataset" "$target/map-endpoints.csv"
for theme in dark light; do
    for extension in png svg; do
        python flight2_heat_plot.py "$dataset" "$target/$theme/periodic-field-temperature-map.$extension" --theme "$theme"
        python flight2_heat_plot.py "$dataset" "$target/$theme/periodic-field-temperature-timing.$extension" --theme "$theme" --timing
    done
done

# Thermal boundary refinement: runbook and analysis notes

This experiment adds an independently seeded, fixed design to the flight-2 screening runs in the same nearest-neighbor fcc-Pd/Fe/Ir(111) reference model. The sampled fields were chosen using the earlier results; only the new seeds enter the probabilities and confidence intervals here. It compares **the same trajectories** at onset windows of 18 and 36 ps. The periodic lattice excludes escape through a physical edge. This is a finite-time stability experiment on a prepared skyrmion, not equilibrium, a measurement of material lifetime, or an exact threshold for a real sample.

- 40 independent trajectories at each of 16 (field, bath-temperature) combinations; 48×48 triangular lattice, 2 fs time step, 0.4 ps sampling; damping 0.1, bath noise switched on at t=0, fixed perpendicular field, initial skyrmion relaxed at the same field (pinned Spirit revision and initial state hashes in protocol.json).
- An event is the onset of a sampled interval with abs(Q) < 0.5 for the following 2 ps. Evolve to 38 ps so that events starting through 36 ps can be confirmed. Use the same rule and consistent censoring at 18 ps; do not count events as permanent by definition. Q is the net winding; if full-Q returns, the statistic alone cannot identify the original core.
- At 20 K, 7 T and 40 K, 5.75 T, add 12 matched-noise 1 fs histories on 48² and 12 independently seeded 2 fs histories on 64² each. These are small sensitivity checks, not convergence certificates.
- Pointwise 95% exact Clopper–Pearson intervals for samples and paired additional-event fraction (whether a trajectory observes the event in (18,36]); 95% simultaneous exact Bonferroni intervals across the 32 primary endpoints when calling individual cells above/below 50%. A bracket means the nearest resolved cells on each side within the sampled design, not proof of monotonicity or a unique 50% crossing. No extrapolation or interpolated lines.

## Start / resume

From the workspace containing the already-prepared `spin-textures-gates`, `spirit-gate-deps`, `flight3-thermal` siblings:

```sh
export PYTHONPATH="$PWD/spin-textures-gates/research/skyrmion-dynamics:$PWD/spin-textures-gates:$PWD/spirit-gate-deps"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python flight3-thermal/run.py --workers 5 >>flight3-thermal/run.log 2>&1
```

Use the same engine and Python paths as the original run. Spirit 2.2.0 local pinned build, Python 3.12 runtime, NumPy, SciPy, Matplotlib, C++17. Verified `thermal_gate.py`, `thermal_heun.cpp`, `src/atomistic.py` match research commit `ee2cce26a1e54852da9da67b4c20f72d155cbe88`; engine SHA256 `1f4efc32ae1a2c955798f0e07c237dbe9b0d4204a53d16e014ac26f01dc5b3b7`. Do not modify those inputs or the tracked checkout. Never run two writers in the same output directory. If an interrupted write left a partial last line, preserve a backup and remove only that incomplete last line before resuming. The runner reloads checkpoint keys and skips finished trajectories. Failed or missing trajectories are never coded as survivors.

```sh
tail -20 flight3-thermal/run.log
wc -l flight3-thermal/runs.jsonl
python flight3-thermal/analyze.py --partial  # optional diagnostics; not conclusions
python flight3-thermal/analyze.py           # exact planned coverage required
MPLCONFIGDIR="$PWD/flight3-thermal/mpl" python flight3-thermal/plot.py
```

`runs.jsonl` is the raw audit data, including sampled Q, seed and event bracket; `protocol.json` fixes the parameter grid and initializer/engine fingerprints; `summary.json` and `endpoints.csv` are compact derived outputs. Figures are SVG/PNG, light/dark. Compare to flight 2 descriptively only. This study does not address gradient/current dynamics, hot null controls beyond the chosen temperatures, equilibrium, or broader materials.

### Reproducing from this repository

The launcher for this checkout is `bash reproduce.sh` with the pinned Spirit Python dependency installed. Set `SPIRIT_PYTHON_PATH` if needed, and `THERMAL_OUTPUT_DIR` to keep checkpoints and regenerated figures outside the checkout. The full analysis bundle includes the raw sampled winding histories. See [results](RESULTS.md).

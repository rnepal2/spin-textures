# Uniform-temperature stability: expanded ensemble

The target is **confirmed loss of winding within a stated time window**, not a long-time device lifetime. Use the same triangular nearest-neighbor reference Hamiltonian and α = 0.1 as the earlier [thermal pilot](thermal_notes.md). This test applies spatially uniform thermal noise, not a temperature gradient or a torque. Both axes are periodic, so a loss cannot be attributed to escape through an open edge.

## What was held fixed

- Start from a zero-temperature skyrmion relaxed at its test field. The starting configuration is reached by field continuation, not an abrupt field step. In each cell size and field the seeds are initialized from the same relaxed state. Its torque residual, Q, energy, lowest tangent curvature, and SHA-256 are in the output.
- The primary experiment uses 48 × 48 sites, 4 or 7 T, 20 or 40 K, and 24 new Gaussian noise seeds per cell of the design. Distinct primary conditions use disjoint random seeds. The controls are a 48² 7 T / 0 K run, eight selected Brownian streams per 7 T temperature repeated with half the timestep, and an eight-run 64² repeat per 7 T temperature. The 64² runs use the same numerical seed labels as the robustness subsets, but changing the number of sites changes the random-number assignment; they are not paired trajectories.
- All runs span 20 ps. Record Q every 0.4 ps. An event begins at the first sampled `|Q| < 0.5` that remains below 0.5 at all observations over the next 2 ps. The onset can therefore be ascertained through 18 ps; runs without confirmed loss are right-censored then. Event brackets have 0.4 ps resolution. Full units and confirmation rule are retained in the output.
- The primary trajectory uses 2 fs timesteps; the paired 1 fs rerun consumes the same two Gaussian increments for each coarse time step. Same-seed results are a numerical agreement check, not additional independent observations. At a given horizon, endpoint intervals are exact 95% Clopper–Pearson binomial intervals per condition, not simultaneous bands or a between-condition significance test.

## Outcomes

| Bias | Temperature | Confirmed losses with onset by 18 ps | Exact 95% interval |
|---|---:|---:|---:|
| 4 T | 20 K | 0/24 | 0–14.25% |
| 4 T | 40 K | 0/24 | 0–14.25% |
| 7 T | 20 K | 14/24 | 36.64–77.89% |
| 7 T | 40 K | 22/24 | 73.00–98.97% |

Under this finite-window protocol, loss is more frequent at 7 T; the observed 40 K fraction is higher than the 20 K fraction at that bias. These are separate, condition-wise uncertainty intervals, not a bound on the difference. The 4 T observations are censored, not indefinitely stable.

## Numerical controls

The 7 T zero-noise control retained net winding through 20 ps. The lowest tangent-Hessian mode of the 7 T starting texture was about 1.58 × 10⁻⁵ meV on both cell sizes; the largest torque residual across all starts was 2.67 × 10⁻⁷ meV or less. All 16 paired 1 fs/2 fs checks had the same event/censor class and reported sample bracket (7 of 8 events at 20 K and 8 of 8 at 40 K in these selected seeds). The separate 64² size check gave 3/8 confirmed losses at 20 K and 8/8 at 40 K. The exact intervals are 8.52–75.51% and 63.06–100%, respectively; the wider-cell check is not a proof of finite-size invariance, especially at 20 K.

The data audit reconstructed observed events, censoring and survival from every recorded below-threshold sample mask across 129 trajectories, checked norm errors and initial states, and computed paired coarse/fine agreement. All seven prior engine tests also pass.

## Reproduce

From the repository root, make the pinned Spirit build available as in [E2](FIELD_GATE.md). Then:

```sh
export PYTHONPATH=.:research/skyrmion-dynamics
export OPENBLAS_NUM_THREADS=1
python research/skyrmion-dynamics/flight_heat_run.py /tmp/heat-expanded.json
python research/skyrmion-dynamics/flight_heat_test.py /tmp/heat-expanded.json
python research/skyrmion-dynamics/flight_heat_plot.py /tmp/heat-expanded.json /tmp/heat-expanded.png --theme dark
```

The result JSON contains event records, one binary sample-index trace per run, exact endpoint intervals, survival summaries, and provenance. Use `--theme light` for a print version; use a `.svg` output for vector graphics. The default run also writes a separate predefined balanced 12-seed checkpoint once those four primary prefixes and the controls complete. Use it only as a 12-seed result; do not combine it with the full data as independent evidence. These are temperature quenches from one relaxed texture per geometry/field. Early evolution includes thermalization, so the survival curves are not an equilibrium rate fit. These data make no claim about long-term retention, transport, laboratory switching fields, or a general monotonic law.

# E3 · Seeded thermal survival

This experiment asks whether a relaxed, initially isolated skyrmion retains its net winding for a **specified** length of time after the temperature is switched on. It is not an equilibrium preparation, a predicted material lifetime, or an experiment in kelvin on a calibrated specimen.

## Model and numerical checks

Use the same [nearest-neighbor triangular monolayer](PHYSICAL_MODEL.md), with damping α = 0.1, magnetic moment 3 μB and gyromagnetic ratio 0.176086 rad/(ps T). Independently initialize at each desired field by using the existing pinned Spirit engine and following zero-temperature relaxed states from 4 T in 0.5 T increments. Confirm charge and maximum tangent residual before running thermal dynamics. The pilots are fully periodic, isolating interior loss from flux through an open edge.

The independent C++ implementation evolves the Stratonovich stochastic LLG using the normalized Heun predictor and corrector. Apply a new zero-mean isotropic thermal field on each spin and step, using standard deviation √(2αkBT/(γμΔt)); reuse the same draw in the predictor and corrector. At 2 fs each draw combines two independent 1-fs Brownian increments from the same seed used in the 1-fs run. This pairs the input noise, without requiring chaotic individual trajectories to agree. Seeds for distinct field/temperature conditions do not overlap within a manifest; the separate 8 T stress test is not pooled with the main ensemble. The sampled instantaneous thermal-field amplitude scales with Δt⁻¹ᐟ² because this is idealized white noise. It is not the laboratory applied field; the random angular increment decreases with √Δt. The build and current results are reproducible with the same standard-library Gaussian distribution; a different C++ implementation need not emit identical random variates.

Seven independent checks cover the effective field against the NumPy Hamiltonian with periodic and strip boundaries, second-order deterministic precession, decreasing energy under zero-noise damping, bit-for-bit replay of one seed, equilibrium statistics against the exact Zeeman Gibbs distribution, loss classification, and censoring/uncertainty. The Gibbs benchmark used 512 uncoupled spins and a 40 ps run at 8 T, 12 K, and α = 0.5: expected mean `s_z` = 0.40178, observed 0.40556 at 4 fs and 0.40443 at 2 fs. The empirical KS distances from the exact continuum CDF were 0.0264 and 0.0344 respectively. These are checks of the noise convention and integration, not evidence of equilibration for the many-spin quenches.

## Observable and uncertainty

Measure Berg–Lüscher `Q` every 0.4 ps. A loss candidate is the first sampled `|Q| < 0.5` that stays below threshold at all sampled points for at least 2 ps. Record the event in its observation bracket and estimate Kaplan–Meier survival using the bracket's upper end, including 95% log–log Greenwood intervals where defined. With the 2 ps confirmation period, the last ascertainable onset time in a 20 ps run is 18 ps; right-censor non-events there. The per-condition end-of-window loss fraction also has an exact two-sided 95% binomial interval (including all-censored or all-event rows). These intervals quantify finite ensembles, not error from the field model, timestep, observation cadence, or event definition.

For a fully periodic domain a sustained global loss cannot be winding leaving through an open edge. This does **not** by itself establish the atomic triangle, collapse symmetry, or identity of an individual texture at the transition. Mechanism labels, edge competition, and a time-resolved close-up of the transition require separately audited higher-cadence snapshots. A tested, source-linked no-event result at a specified horizon is useful, but is never a lower bound on every trajectory, proof of protection, or evidence of an infinite mean lifetime.

## Matched 4 T and 7 T pilot

Each row is a separate eight-seed ensemble using the same 48 × 48 periodic lattice, initialized at its stated field. Run for 20 ps on each paired Brownian path with both 2 fs and 1 fs timesteps. These are counts of first confirmed loss by the common 18 ps onset horizon.

| Field | Bath temperature | Losses at 2 fs | Losses at 1 fs | Exact 95% interval for loss fraction |
| --- | --- | --- | --- | --- |
| 4 T | 20 K | 0 / 8 | 0 / 8 | 0–36.9% |
| 4 T | 40 K | 0 / 8 | 0 / 8 | 0–36.9% |
| 7 T | 20 K | 4 / 8 | 4 / 8 | 15.7–84.3% |
| 7 T | 40 K | 6 / 8 | 6 / 8 | 34.9–96.8% |

All individual event/censor indicators and the 0.4 ps event brackets agreed across the timestep pair. This is grid-specific evidence that thermal net-winding loss is more accessible at the higher field, not evidence for a precise temperature dependence or convergence in window length/size. Even at 4 T, the sample places a weak bound on finite-window loss: zero of eight is compatible with probabilities up to about 37%. The 7 T uncertainty intervals overlap; do not read the differences between temperatures as validated. See the [trace manifest](results/thermal-pilot.json) for starts, build hash, seeds, unit-norm checks, event brackets, and censoring.

## 8 T stress case and zero-noise control

At 8 T (near the static upper end of the isolated-skyrmion branch in this model), the same relaxed initial state was used for a deterministic control and thermal stress test. The control retained Q = −1 throughout 12 ps at both 1 and 2 fs. At 20 K, all 6 of 6 seeds in the separate stress-test seed bank lost net winding within the 10 ps observable onset window at both resolutions (exact 95% interval for the loss fraction: 0.541 to 1.000). The two resolutions pair the same six Brownian paths and are not 12 samples. The stress and control runs use a shorter window than the 4/7 T pilot; compare them at common times, not as an endpoint dose response. These runs isolate a finite-time contrast under the model; there is no implication of a laboratory field or temperature threshold. See [stress traces](results/thermal-8T-stress.json) and [deterministic controls](results/thermal-8T-control.json).

## Next validation

Re-run the ensemble on wider strips and periodic controls, starting well inside the strip and controlling edge distance. Distinguish boundary flux from an atomically localized topology change, preserve ambiguous events separately, and use cause-specific event histories with right-censoring. Repeat with independently seeded thermalized starts (separate from the current quench semantics), larger ensembles and longer windows. Independently validate the temperature dependence of edge and interior rate prefactors, including the along-edge near-translation mode where appropriate. For scale at 4 T only, the matched 6.69 meV barrier difference contributes a factor of about 13.3 at 30 K to the edge/interior rate ratio; the actual ratio also depends on the prefactors. Do not use these strip barriers to fit this periodic simulation or use a zero-event cohort as a lifetime measurement.

## Reproduce

From the repository root with Spirit at the revision pinned by E2, SciPy/NumPy, and a C++17 compiler:

```sh
export PYTHONPATH=.
export OPENBLAS_NUM_THREADS=1
python research/skyrmion-dynamics/thermal_tests.py
python research/skyrmion-dynamics/thermal_gate.py /tmp/thermal-pilot.json
```

For the separate 8 T stress ensemble and matched deterministic controls:

```sh
python research/skyrmion-dynamics/thermal_gate.py /tmp/thermal-8T-stress.json \
  --fields 8 --temperatures 20 --seed-base 887711 --members 6 --workers 2 --duration 12
python research/skyrmion-dynamics/thermal_gate.py /tmp/thermal-8T-control.json \
  --fields 8 --temperatures 0 --seed-base 999811 --members 1 --workers 2 --duration 12
```


With matplotlib and (for the optional movie) FFmpeg:

```sh
python research/skyrmion-dynamics/thermal_plot.py /tmp/thermal-survival.png \
  /tmp/thermal-pilot.json /tmp/thermal-8T-stress.json
python research/skyrmion-dynamics/thermal_replay.py /tmp/thermal-matched.mp4
```

The movie is a separate visual replay using one preset seed per field with common noise, not an independent ensemble or a mechanism audit. It shows the computed physical time at 20 K for 4 T and 8 T; Q is sampled every 0.06 ps in this replay. The plotted experimental 8 T ensemble uses separate seeds.

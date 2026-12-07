# Thermal-gradient transport: dose and geometry checks

**Question:** does reversing a prescribed thermal-bath profile reverse the displacement, and does the effect survive at weaker imposed slopes? This is a transport test, separate from uniform-bath survival. It does not calibrate a heat current or identify a dominant microscopic driving mechanism.

## Methods and checks

The stochastic triangular-lattice model follows [the first gradient test](gradient_notes.md). Use 4 T perpendicular bias, a unit-spin nearest-neighbor Hamiltonian, damping 0.1, and start from the zero-temperature relaxed periodic skyrmion. Switch on the baths at the start of the finite trajectory; this is not a steady-state mobility measurement. Prescribe local baths `T(y) = 25 K ± A sin[2π(y − y₀)/Lᵧ]` and a uniform 25 K control. The initial slope magnitude is `2πA/Lᵧ`, not the mean slope around the periodic domain. For 36² sites with `Lᵧ = 8.48 nm`, amplitudes 1.5, 3, 6 and 12 K span initial slopes approximately 1.11, 2.22, 4.45 and 8.89 K/nm. Even the weakest is a steep nanoscale test; it is not a device calibration. The local coefficients of the Hamiltonian are fixed, not fitted functions of temperature.

Use 32 ps, sample every 1 ps, and retain a two-picosecond persistence gate for `abs(Q)<0.5` events. A non-event is right-censored at 30 ps for event onset; for tracks requiring an intact core, a missing or ambiguous center is never imputed. The core is a periodic circular center from the squared magnetization deficit, unwrapped before conversion from primitive to Cartesian coordinates. Compare both y along the forward gradient and x across it.

Each fresh seed contributes a matched forward, reverse and uniform triplet at each coarse dose. The same seed and time-indexed noise are deliberately reused across bath variants, and within the timestep-refinement subset. A duplicated uniform path is one control path, not an independent observation. Form the odd displacement `(Δr₊ − Δr₋)/2`, controlling for direction-independent finite-sample drift. The even displacement minus uniform is a secondary check. Use componentwise Student-t intervals across independent seed triplets. A descriptive along-gradient dose trend is fitted **within each seed** and uncertainty is across seed slopes, rather than treating the multiple baths as independent replicates. Dose and component intervals are not simultaneous and no significance is inferred simply from an endpoint sign.

## Presentation results

The 36² results below use the ten fresh paired seeds at 2 fs. Intervals are 95% and componentwise.

| Initial slope (K/nm) | Toward the warmer side, paired Δy (nm) | Across gradient, paired Δx (nm) | Confirmed losses per bath |
| ---: | ---: | ---: | ---: |
| 1.111 | +0.141 [0.115, 0.167] | −0.004 [−0.035, +0.028] | 0/10 |
| 2.223 | +0.283 [0.245, 0.322] | −0.010 [−0.064, +0.044] | 0/10 |
| 4.446 | +0.559 [0.504, 0.615] | −0.035 [−0.135, +0.065] | 0/10 |
| 8.891 | +1.055 [0.961, 1.149] | −0.051 [−0.250, +0.148] | 0/10 |

For the four tested slopes the along-gradient response increases with slope. The descriptive within-seed dose slope is **0.117 nm per (K/nm)** after 32 ps (95% interval 0.106–0.128), not a mobility coefficient or an extrapolation outside the range. The strongest result also agrees with the independently seeded first pilot (1.070 nm). Transverse intervals contain zero at each dose, which does not establish a zero transverse response. At the 2.223 K/nm setting, the 1 fs subset (four of the same ten seeds) gives **+0.278 nm** [0.192, 0.365], with maximum equal-seed endpoint-coordinate difference **0.0118 nm** relative to 2 fs.

At the matched initial slope of 2.223 K/nm on 48² sites (six new seeds), the response is again warmward in 6/6 paired runs: **+0.479 nm** [0.362, 0.597], versus +0.283 nm on 36²; transverse −0.005 nm [−0.163, +0.153]. The larger cells also lengthen the bath period (8.48 to 11.31 nm) and require a larger amplitude (3 to 4 K), so the magnitude cannot be called size-converged. The six-seed uniform control has a finite-window drift of −0.379 nm along y, illustrating why common-noise contrasts matter. There were no confirmed losses in the 48² series (0/6 per bath, exact 95% upper loss fraction ≈0.46).

Every complete coarse seed pair favored positive y at all four doses. No winding losses were confirmed, but 0/10 leaves a two-sided exact 95% upper loss fraction of about 0.31 for each bath at this window. The compact record and verification script retain distinct onset censoring and drift cohort denominators.

## What this means

At model scale, temperature nonuniformity can translate a skyrmion while leaving winding intact; it is not the same intervention as raising a uniform bath temperature. The modeled local baths do not supply a calibrated heat flux or isolate entropic, magnonic and transport contributions. Real-space imaging in insulating Cu₂OSeO₃ found hotward motion under heat flow ([Yu et al.](https://doi.org/10.1038/s41467-021-25291-2)); separate thin-film work found coldward motion with multiple interacting torques ([Wang et al.](https://doi.org/10.1038/s41928-020-00489-2)). Micromagnetic modeling also shows how temperature-dependent material parameters and magnetostatics can reverse the behavior ([Raimondo et al.](https://doi.org/10.1103/PhysRevApplied.18.024062)). These results contextualize the direction, not translate the simulated displacements into a lab speed.

## Reproduction

Run from the repository root with the pinned Spirit build available:

```sh
export PYTHONPATH=. OPENBLAS_NUM_THREADS=1
python research/skyrmion-dynamics/flight_gradient_sweep.py /tmp/gradient-36.json
python research/skyrmion-dynamics/flight_gradient_sweep.py /tmp/gradient-48.json \
  --size 48 --amplitudes 4 --fine --seeds 6 --refine 0 --seed 232611
python research/skyrmion-dynamics/flight_gradient_export.py /tmp/gradient-flight.json \
  /tmp/gradient-36.json /tmp/gradient-48.json
python research/skyrmion-dynamics/flight_gradient_plot.py /tmp/gradient-flight.json \
  /tmp/gradient-flight.svg --theme dark
```

Use `flight_gradient_verify.py /tmp/gradient-flight.json` to reconstruct paired means, intervals, control reuse and matched timestep differences independently. The optional `flight_gradient_motion.py /tmp/gradient-36.json /tmp/gradient.mp4 --theme dark --amplitude 12` shows sampled center tracks (not an interpolated movie of unrecorded spins). The sweep retains full per-seed sampled trajectories in its original output. The compact export preserves per-seed endpoints, the observed/censored outcomes and event brackets, and the ensemble trajectory used for the figure.

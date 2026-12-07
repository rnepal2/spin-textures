# Field × spin torque × temperature: stability atlas pilot

These are **finite-time outcomes of one isolated skyrmion**, not equilibrium
phases. The series uses the previously cross-checked atomistic reference
Hamiltonian, a relaxed 4 T starting texture in an open strip (periodic along
the 48-site repeat, 48 rows across), damping 0.1, and +y torque polarization.
The bath is turned on at time zero and held at its labeled temperature
through pulse and recovery; the starting spin configuration, not a
pre-equilibrated warm ensemble, is common. The rectangular pulse applies
the peak field (4, 6, or 8 T) and damping-like torque (0, 0.3, or 1 T
field-equivalent) together from 0 to 36 ps. The next 80 ps restores 4 T
and removes torque. Equivalent torque is **not** field or measured current
density. The 2 fs stochastic Heun step uses paired Gaussian increments for matched
1 fs refinement. The same indicated seeds across conditions assist direct
contrasts, not pooled sample counts.

- Primary pilot: nine cells per temperature, one deterministic run at 0 K,
  two trajectories each at 20 and 40 K. Show all cells and raw counts;
  no interpolated boundaries, precise probabilities, or universal thresholds.
- Onset: sampled |Q| < 0.5 for at least 2 ps, using 0.4 ps frames. If that
  cannot be confirmed by 116 ps, the observable onset window ends at 114 ps.
- Route: settle over the last 4 ps. Jointly inspect Q, net outward topological
  charge, and the residual Q(t) − Q(0) + outward charge. For the reference
  starting Q ≈ −1, a settled flux near −1 with balance near zero is consistent
  with edge escape; flux near zero with balance near +1 is consistent with
  interior collapse. Mixed or unsettled evidence is left unresolved. This is
  a net-route diagnostic, not evidence that there were no transient crossings
  or that a thermal route is unique. Keep loss and route distinct.
  A retained outcome requires Q near −1 and small net balance over the final
  4 ps. A noisy trace without a confirmed loss is not automatically labeled
  retained; it can be unresolved.
- Motion: report measured displacement alongside Q when possible. Do not
  equate Brownian motion or transient core deformation with net driven transport;
  compare zero-torque and periodic controls before drawing transport regions.
- Replay: when available, show a matched single seed per temperature and
  synchronously render actual simulated spin frames, simulated time and Q.
  A single replay is not a probability estimate.

```sh
export PYTHONPATH=".:research/skyrmion-dynamics:../spirit-gate-deps"
export OPENBLAS_NUM_THREADS=1
python research/skyrmion-dynamics/stability_atlas_test.py
python research/skyrmion-dynamics/thermal_tests.py
python research/skyrmion-dynamics/stability_atlas_pilot.py /tmp/stability-atlas --workers 8 --members 2
python research/skyrmion-dynamics/stability_atlas_plot.py /tmp/stability-atlas /tmp/stability-atlas/pilot
python research/skyrmion-dynamics/stability_atlas_movie.py /tmp/stability-atlas /tmp/stability-atlas/matched.mp4
```

Next: repeat selected cells with 1 fs, wider strips and periodic boundaries,
then allocate more thermal seeds to the cells that mix outcomes or change
route. Test the sensitivity to the bath activation protocol and to the
observation window before treating the maps as final.

## Measured first pass

All 27 primary cells (45 runs) and all 9 auxiliary 30 K cells (18 runs)
completed. At 0 K, 8 T gave a 1.6–2.0 ps interior charge-loss bracket at
all three torques. At 4 T and 1 T-equivalent torque, the 0 K charge-loss
bracket was 48.8–49.2 ps with settled outward flux near −1. At 20 K in
that same cell both seeds escaped (70.4–70.8 and 80.4–80.8 ps). In the
20 K, 6 T, 1 T-equivalent cell, one seed retained winding and one
showed interior loss (31.2–31.6 ps).

At 40 K, all 12 runs at 6–8 T reached the sustained low-|Q| criterion
but had unresolved routes; the six 4 T runs had unresolved final states
without a sustained low-|Q| event. At 30 K four runs retained winding,
eight reached the low-|Q| criterion with unresolved routes, and six had
unresolved final states without a confirmed event. Large strip-wide
Q fluctuations are not themselves evidence that the original core
annihilated. A core-local analysis plus a matched background control
is needed before making a high-temperature mechanism claim. See
[`results/stability-atlas-pilot-summary.json`](results/stability-atlas-pilot-summary.json).

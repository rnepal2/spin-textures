# Validation record

Tested on 25 December 2026 using CPython 3.12.16, Spirit 2.2.0
(`e82250d3b1441`), GCC 14.2.0 and FFmpeg 7.1.6, with the Python package
versions in requirements.txt.

- The source data SHA-256 manifest and initial-state lattice charges passed.
- The archived field grid (255), warm-pair counts (20 K: 0/24 vs 10/24;
  40 K: 10/48 vs 20/48), the 40/60 K atlas matched condition and all
  three warm atlas class totals were independently checked from records.
- Both numerical figures regenerated with pixel-identical raster outputs.
  All 688 decoded frames of the three published movies matched the original
  render (120 deformation, 265 pulse timing, 303 transport and collapse).
  The combined transport clip may differ in the container metadata.
- Independent compiled RK4 replays of the 6.5 T paired field pulses gave
  retained and lost winding, with field work 44.52984 and 98.57992 meV.
  At 4 ps, 3.5 versus 4 T-equivalent torque yielded retained and lost
  winding on the periodic 64 × 64 lattice.
- A seeded 20 K double-pulse pair (seed 762120) gave conserved winding
  at 2.5 ps separation and loss at 5 ps, agreeing with the archived outcomes.
- The 0 K, 8 T, zero-torque original-core atlas control reproduced an
  interior collapse, with concordant local unit-degree source and negligible
  physical-edge flux.
- These are targeted reproducibility checks, not fresh reruns of every
  trajectory in the atlas or all full ensembles. The frozen evidence preserves
  the results of the original larger simulation campaigns.

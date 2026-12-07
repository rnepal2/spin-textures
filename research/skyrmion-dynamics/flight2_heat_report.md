# Periodic winding loss under fixed field and a uniform temperature quench

**Question.** Once a skyrmion is prepared in a film with no open edge, how often does its net winding disappear within a known time after heating? This is neither an equilibrium phase diagram nor a measurement of skyrmion lifetime.

## Design

- Periodic 48 × 48 triangular lattice, initialized in a low-gradient \(Q=-1\) texture at each observation field, using zero-temperature Spirit field continuation from 4 T. The field never changes during a trajectory; at time zero, only uniform thermal noise is applied. There is no current, edge, defect, or spatial temperature gradient. Do not equate this protocol with the separate field-pulse tests.
- Applied perpendicular fields 4, 5, 6, 6.5, 7, 7.5, 8 T; temperatures 10, 20, 30, 40, 60 K. This includes 0.5 T field sampling in the upper part of the grid and 10 K steps around the lower-temperature transition region. The complete design has 24 new independent seeds per cell (840 primary trajectories). Seeds are not drawn from the earlier periodic thermal ensemble.
- Reference fcc-Pd/Fe/Ir(111)-motivated **effective nearest-neighbour** spin model: exchange 7.10 meV, interfacial DMI 2.272 meV, perpendicular anisotropy 0.497 meV, moment 3 \(\mu_B\), lattice spacing 0.272 nm, Gilbert damping 0.1. Stochastic LLG uses a normalized Heun step and the same thermal-noise realization in predictor and corrector; see the earlier Spirit and thermal-noise verification gates. Damping is a model choice, not measured on a specimen here.
- Trajectories run for 20 ps at 2 fs, saving sampled winding every 0.4 ps. Loss is the first sampled \(|Q|<0.5\) followed by five consecutive samples also below 0.5 (a 2 ps confirmation span). Thus an onset at up to 18 ps can be certified; if none is certified, right-censor at 18 ps. This is a **first persistent net loss** criterion, not a guarantee of irreversibility, or a reconstruction of sub-frame topology.
- Seven zero-temperature controls start at the corresponding skyrmion state. Three cells have eight preselected matched-Brownian-path 2 fs → 1 fs pairs; 64 × 64 repeats at two cells use 12 independent seeds each. Separate warm controls at 6 and 8 T start from a uniform magnet (four seeds per field and temperature) at 40 and 60 K to check whether this protocol generates net winding from nothing.
- Each main tile is a measured endpoint fraction at one tested coordinate, not a continuous inference or grid-cell average. Its pointwise exact 95% Clopper–Pearson interval is in the data. The certainty panel separately uses simultaneous 95% limits (35-cell Bonferroni); a cell resolves the 50% level only if its full adjusted interval lies to one side. Interpolation, if shown, stays within nonambiguous adjacent 2×2 cells with all four corners resolved; no extrapolation and no assumed monotonicity. The 60 K row is excluded from interpolation because the hot uniform-start controls generate winding. The 6, 12, and 18 ps views reuse exactly the same runs and same 2 ps confirmation rule.

## How to reproduce

From this directory, with the pinned Spirit Python package installed and the repository root on Python's path:

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONPATH=../..:$PYTHONPATH
python flight2_heat_run.py results/flight2-heat-map.json /path/to/local-checkpoint.jsonl --workers 3
python flight2_heat_nulls.py results/flight2-heat-hot-nulls.json --temperature 60
python flight2_heat_nulls.py results/flight2-heat-warm-nulls.json --temperature 40
python flight2_heat_modes.py results/flight2-heat-initial-modes.json
python flight2_heat_audit.py results/flight2-heat-map.json --output results/flight2-heat-audit.json
python -m unittest flight2_heat_test
python flight2_heat_plot.py results/flight2-heat-map.json map.svg --theme dark
python flight2_heat_plot.py results/flight2-heat-map.json timing.svg --theme dark --timing
```

The checkpoint contains completed trajectories (a single writer only); main JSON is replaced atomically for predeclared balanced prefixes. Do not combine runs from different engines or initialization hashes. Use the same source versions at restart. Results exported from fewer than 24 seeds per primary cell are labeled by prefix size.

## Scope and comparison

Open-edge escape is excluded by the periodic boundary. Net-charge loss is consistent with *some* interior topological change; the map does not identify a microscopic route or imply one triangle always carries the whole transition. The sudden temperature switch does not prepare a finite-temperature equilibrium ensemble. A high-field loss rate or activation barrier cannot be inferred from this finite, short protocol; the almost-certain cells also hide variation in onset times. A low observed count does not demonstrate absolute stability. Near-zero translation-like lattice modes need not signify a radial instability; the accompanying mode file compares low Hessian modes with discrete translation directions.

- [von Malottki et al., Enhanced skyrmion stability due to exchange frustration (2017)](https://pmc.ncbi.nlm.nih.gov/articles/PMC5615047/) found that the nearest-neighbour approximation can understate collapse stability even if it reproduces static skyrmion profiles.
- [Muckel et al., Experimental identification of two distinct skyrmion collapse mechanisms (2021)](https://doi.org/10.1038/s41567-020-01101-2) distinguishes two microscopic collapse routes in Pd/Fe/Ir(111); this map does not distinguish them.
- [Impact of higher-order exchange on the lifetime of skyrmions and antiskyrmions (2026)](https://doi.org/10.1038/s41524-026-02034-9) uses a richer Hamiltonian and rate theory to map changes in lifetimes. Its lifetime contours are **not** values to compare directly against finite-window quench probabilities.

## Control observations

All eight 40 K uniform-start runs (6 and 8 T, four each) stayed at zero net winding in every sampled frame. Seven of eight 60 K runs reached nonzero net winding; at 6 T, one uniform-start trajectory had seven successive samples with \(|Q|\geq0.5\) spanning 2.4 ps. Such events can replace or cancel the original texture's contribution: at 60 K, net winding is not an identity tracker. The 60 K row is marked and its raw endpoint counts are retained as net-charge observations. These null tests do not guarantee absence of transient events below the 0.4 ps sampling scale, and not all fields were tested.

The field-matched initialization had \(|Q+1|<2×10^{-15}\) and max tangent residual \(<3.1×10^{-7}\) meV in all nine cells. The two softest constrained Hessian modes in all starts overlap strongly with finite-difference translations; tiny negative values in some starts indicate weak pinning directions, not observed deterministic collapse.

## Exploratory transition refinement

The first balanced four-seed preview was frozen before selecting five off-grid midpoints: 7.25 T at 10 K; 6.75 and 7.25 T at 20 K; 6.25 T at 30 K; and 5.5 T at 40 K. Each refinement cell uses 24 new seeds with no overlap with the main map. These are targeted conditional measurements, with cellwise intervals, not a reason to interpolate or reconstruct a new continuous boundary. The selection hash in the refinement output points to `results/flight2-heat-refinement-design-n4.json`, and the source script can rerun the five cohorts independently.

## Complete 24-seed main results

Persistent sampled loss of net winding by 18 ps, out of 24 independent seeds per cell:

| Bath T | 4 T | 5 T | 6 T | 6.5 T | 7 T | 7.5 T | 8 T |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 10 K | 0 | 0 | 0 | 0 | 1 | 10 | 24 |
| 20 K | 0 | 0 | 0 | 2 | 11 | 23 | 24 |
| 30 K | 0 | 1 | 5 | 16 | 20 | 24 | 24 |
| 40 K | 0 | 2 | 14 | 20 | 24 | 24 | 24 |
| 60 K† | 0 | 8 | 21 | 24 | 24 | 24 | 24 |

† Net winding does not identify the seeded texture at 60 K. In this row, 71/125 confirmed losses were followed by at least one sampled rebound in nonzero net winding before the 20 ps endpoint. This was 0/293 in the four cooler rows. This comparison is descriptive; the available post-confirmation observation time varies with the first loss time. All seven 0 K controls retained winding.

At fixed 10 K, 7 T gave 1/24 loss (pointwise exact 95% 0.1–21.1%), and 8 T gave 24/24 (85.8–100%). At fixed 7 T, the count was 1/24, 11/24, 20/24 and 24/24 at 10, 20, 30 and 40 K. The **same** 7.5 T/10 K cohort gave 1/24 confirmed onset by 6 ps, 5/24 by 12 ps and 10/24 by 18 ps. Even 0/24 observed losses corresponds to an upper pointwise 95% limit of 14.25%; this does not rule out rarer or later events.

In matched-noise runs, 1 fs and 2 fs agreed on observed event status for 8/8 trajectories at 7 T/30 K and at 8 T/10 K, but only 5/8 at 6 T/60 K; agreement on status **and** sampled onset was 6/8, 7/8 and 3/8, respectively. This is evidence for the two selected checks, not a convergence certification over the whole map. The independent 64² checks gave 9/12 versus 20/24 at 7 T/30 K and 10/12 versus 21/24 at 6 T/60 K. These small checks do not demonstrate size invariance.

The independent audit reconstructed the event brackets, total events, censoring, endpoints, exact intervals, and controls from 895 primary/control trajectory records. The additional uniform-start nulls number 16. On three selected constant-field trajectories the pulse-enabled engine's no-pulse calculation was bit-for-bit identical to the prior engine's, at 0 K and 40 K with 2 fs and at 60 K with 1 fs.

## Complete midpoint supplement

| Field | Temperature | Loss by 18 ps | Pointwise exact 95% interval |
| ---: | ---: | ---: | ---: |
| 7.25 T | 10 K | 5/24 | 7.1%–42.2% |
| 6.75 T | 20 K | 9/24 | 18.8%–59.4% |
| 7.25 T | 20 K | 18/24 | 53.3%–90.2% |
| 6.25 T | 30 K | 9/24 | 18.8%–59.4% |
| 5.5 T | 40 K | 3/24 | 2.7%–32.4% |

The audit independently reconstructed onsets and verified all 120 seeds were distinct from the main map, with identical engine metadata and a matching frozen selection-preview hash. The midpoint observations refine location, not mechanism: none supports drawing a precise continuous threshold through the main grid.

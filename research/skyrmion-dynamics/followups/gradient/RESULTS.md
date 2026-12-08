# Gradient motion without winding loss

These are local stochastic-bath, constant-coupling reference-model results at 4 T and 25 K spatial mean. Periodic cell: no physical edge.

- At 40 ps, reversing the short gradient gave a paired direction-odd warmward displacement of 0.388 nm [0.350, 0.427] in 36² (20 seed pairs) and 0.379 nm [0.304, 0.454] in 72² (16 pairs). Same-waveform paired size contrast −0.005 nm [−0.096, +0.086]; no size effect resolved, not an equivalence test.
- In 72² with the same initial gradient magnitude, the longer wave range/curvature changes the drift. Whole-box estimate 0.885 nm [0.791, 0.980] on the main long-wave cohort. For the five exact guided replays and core-only estimator, short 0.425 [0.313, 0.538] nm, long 0.710 [0.520, 0.900] nm, paired long−short 0.284 [0.196, 0.373] nm. These five are an estimator audit, not five additional independent primary seeds.
- The whole-box estimator overstates early motion: at 1 ps, long waveform +0.243 [0.227, 0.260] nm, versus core-only +0.003 [−0.001, +0.006] nm. The warm side changes the background. Do not infer a transient speed from the whole-image trace. Direction across the applied gradient was not stable across profile and estimator checks.
- All 6,232 sampled Q values from the 152 main trajectories stayed −1 (41 per trajectory); no onset seen through 38 ps under the 2 ps persistence rule. This is motion, not bulk breakdown, for these tests and duration.
- Reported displacement brackets are pointwise 95% intervals across matched seed blocks. Not a prediction for a real material, a universal warmward rule, or a claim about infinite-time stability.

See README.md for bath shape, solver and provenance. In the full study bundle, `36.json` and `72.json` are complete primary histories, `local-audit.json` is the independent-estimator exact replay output. Compare the audit with the whole-box overview before interpreting the early-time curves.

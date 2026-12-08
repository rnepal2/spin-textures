# Waiting longer changes the measured stability

We completed 688 periodic atomistic trajectories: 640 independently seeded primary runs across 16 field–temperature combinations, plus 48 time-step and cell-size controls. Both observation windows reuse the same trajectory; the later endpoint is not an independent cohort. An event is a sampled onset with net |Q| < 0.5 for the following 2 ps. In this protocol temperature is switched on around an already-relaxed skyrmion at fixed perpendicular field, with no physical edge, torque or field pulse.

At 20 K and 7 T, 24/40 had a confirmed winding-loss onset by 18 ps (60%, pointwise 95% interval 43–75%), versus 32/40 by 36 ps (80%, 64–91%). The paired additional-event count is 8/40 (20%, 9–36% exact 95% interval). Across the selected grid, 195/640 versus 322/640 lost winding; this is descriptive of this grid, not an estimate at a common field or temperature. None of the 322 primary losses had full |Q| return above 0.5 before the 38 ps simulation ended.

The 95% simultaneous intervals across 32 endpoints resolve one two-sided bracket: 10 K and 36 ps places below-half at 7.00 T and above-half at 7.75 T. Within that bracket, 7.25 T is 12/40 and 7.50 T is 29/40, but neither point excludes one-half after adjustment. At 20 K the 36 ps fraction is 20/40 at 6.75 T and 32/40 at 7 T; the tested low-field side does not clear the adjusted below-half criterion. No other temperature/window has both sides resolved. The chart therefore plots measured probabilities and brackets, not a continuous line.

At the two selected conditions (20 K/7 T and 40 K/5.75 T), all 24 matched 1 fs versus 2 fs comparisons agreed on classification in both windows. On the independent 64² controls the event counts were 5/12 and 10/12 at 20 K/7 T; 2/12 and 5/12 at 40 K/5.75 T. Those smaller cohorts check sensitivity; they do not establish exact size independence.

This is finite-time metastability of a prepared state in a published-parameter reference model, not an equilibrium phase boundary or an experimental lifetime. See README.md, protocol.json and the supplied full raw winding traces for reproducibility.

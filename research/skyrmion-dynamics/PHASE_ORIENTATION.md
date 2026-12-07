# Mixed-DMI phase check: does rotating the cell explain the mismatch?

The [first phase comparison](PHASE_REPRODUCTION.md) did not recover the published Fig. 8 ordering for the 5:1 mixed Rashba/Dresselhaus model at normalized coordinates $(A_s J/D^2, HJ/D^2)=(0.6,1.3)$. The square and three-wave seeds were initially aligned to the two laboratory axes. Here both cell axes were rotated together through 15°, 30°, 45°, 60°, 75°, and 90°, while the DMI tensor remained fixed in laboratory coordinates. The cell axes remained perpendicular; the two lengths were optimized independently. Each angle used two seeds for each branch and 25, 37, and 49 sites per cell axis.

| Orientation | Square candidate | SkX candidate |
| ---: | ---: | ---: |
| 0° (prior run) | −0.731467637 | −0.732538961 |
| 15° | −0.731480616 | −0.732405500 |
| 30° | −0.731510688 | −0.732183645 |
| 45° | −0.731527618 | −0.732121311 |
| 60° | −0.731510688 | −0.732253257 |
| 75° | −0.731480616 | −0.732449806 |
| 90° | −0.731467637 | −0.732542980 |

All six new pairs passed the recorded grid, seed, tangent residual, scale, and charge checks. The best sampled square was at 45°, and the best sampled SkX was at 90°. In the paper's normalized energy-density units, the best tested square remained about 0.0010154 above the best tested SkX. Rotating a rectangular cell therefore did not explain the ordering in this test. This is not a proof of the equilibrium phase: shear, alternative supercells and seeds, global optimization, and exact replication of the original solver settings remain untested. Different orientations also need not represent the same physical motif after relaxation.

Run from the repository root:

```sh
export OPENBLAS_NUM_THREADS=1
mkdir -p /tmp/phase-orientation
for angle in 15 30 45 60 75 90; do
  python research/skyrmion-dynamics/phase_orientation.py \
    "/tmp/phase-orientation/${angle}.json" --angle "$angle"
done
python research/skyrmion-dynamics/phase_orientation.py \
  /tmp/phase-mixed-orientation.json --combine /tmp/phase-orientation/*.json
```

[Saved results](results/phase-mixed-orientation.json) include all tested grid and seed diagnostics. The 0° baseline is in the separate [phase-reproduction record](results/phase-reproduction.json).

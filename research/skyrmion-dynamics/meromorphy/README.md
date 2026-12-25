# Topological protection in skyrmions: how strong is it?

Companion numerical package for Rabindra Nepal's Meromorphy article. It contains
the atomistic model, simulation drivers, initial states, frozen numerical data,
and the scripts for regenerating the figures and animations. The article is
an account of original computational experiments, not a claim of universal
device thresholds or an equilibrium magnetic phase diagram.

The underlying reference Hamiltonian and original research engines are shared
with [the skyrmion dynamics project](../README.md) and
[`src/atomistic.py`](../../../src/atomistic.py). The baseline for these experiments
was commit `1edb1c96c9609fc01e71d4f144f2bb094d9fe933`. Changes in this package are
mostly organization, explicit inputs and reduced movie-frame storage; the
original equations and numerical data have been retained.

## Quick start

From a checkout of this repository, enter this directory:

```sh
cd research/skyrmion-dynamics/meromorphy
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python reproduce.py verify
python reproduce.py figures
```

Tested with Linux x86-64, Python 3.12.16, and the pinned Python packages,
including Spirit 2.2.0 (revision `e82250d3b1441`). For new simulations,
a C++17 compiler (`c++`, or `CXX` for supported build helpers) is required.
To render movies, install FFmpeg with libx264 and the DejaVu Sans fonts.

All commands write to the ignored `outputs/` directory by default; use
`python reproduce.py --output /path/to/results <command>` to choose another.
Compiled kernels and caches are kept under the ignored `build/`. No frontend
dependencies, website server, API keys, external datasets, or network requests
are required after installing the Python packages.

## Reproduce the article

| Result | Data / command |
| --- | --- |
| Prescribed smooth deformation (Q stays −1) | `python reproduce.py movies` (analytic texture; not physical dynamics) |
| Motion in open vs periodic films, and periodic interior torque collapse | `movies`; the exact time series and displayed out-of-plane components are in `data/movies/` |
| Contrasting 6.5 T field pulses and delay-dependent annihilation | `movies`; actual atomistic spins in the displayed window, radii, fields and Q are in `data/movies/field-gap-*.npz` |
| Radius oscillations and repeated collapse/survival windows | `figures`; archived 48 × 48 zero-temperature trajectories |
| 0, 20, 40, 60 K finite-time stability atlas | `figures`; deterministic brackets, frozen fitted model coefficients and per-seed outcome labels |
| Reported warm paired-loss counts, torque thresholds, field thresholds, and atlas counts | `verify`; checks SHA-256 data integrity, charge and source records |

`figures` produces `breathing-delay-windows.svg/.png`,
`stability-atlas.svg` and `stability-atlas-mobile.png`. `movies` produces
`smooth-deformation.mp4`, `pulse-timing.mp4` and
`transport-and-escape.mp4` from the numerical frame archive; the latter is
the concatenation of the open/periodic comparison and the high-torque
comparison. It also saves intermediate clips. These commands do not run the
dynamics or refit the atlas. After generating both, run
`python reproduce.py verify-render` to compare decoded figures and movie frames
with the original article render (the tested fonts, matplotlib and FFmpeg
versions are necessary for exact pixels). Movie data contain only the fields and
frame projections needed by the renderer; raw full-lattice frames can be
regenerated with the simulation drivers.

## Run the physics

The quick numerical smoke check independently compiles the kernels and
reruns paired examples from the article:

```sh
python reproduce.py smoke
python reproduce.py smoke --atlas  # also replay an original-core collapse audit
```

Examples (time is in ps; fields in T; torque is a field-equivalent coefficient):

```sh
# Same 6.5 T field pulses, two different delays.
python reproduce.py --output outputs/short field --peak 6.5 --gap 2.5 --frames
python reproduce.py --output outputs/long field --peak 6.5 --gap 5 --frames

# The nonmonotone preparation effect.
python reproduce.py --output outputs/preparation field --peak 7.30 --second-peak 7.25 --gap 3.25

# Single 1.4 ps pulse near the model-specific threshold.
python reproduce.py --output outputs/single field --peak 7.397 --single --size 48 --dt .002 --recovery 24

# Periodic film: torque amplitude and duration.
python reproduce.py --output outputs/torque-low torque --amplitude 3.6 --duration 4 --cadence .25
python reproduce.py --output outputs/torque-high torque --amplitude 3.7 --duration 4 --cadence .25

# Same Gaussian noise stream for both pulse intervals.
python reproduce.py --output outputs/thermal-short thermal --temperature 20 --seed 762120 --gap 2.5
python reproduce.py --output outputs/thermal-long thermal --temperature 20 --seed 762120 --gap 5

# An individual 36 ps field-torque pulse followed by 80 ps recovery.
python reproduce.py --output outputs/atlas-control atlas --field 8 --torque 0 --temperature 0 --seed 0
```

For complete reruns of the original primary field grid (255 conditions),
periodic torque grid (50), warm paired ensemble including controls (240)
and the long-delay field experiment (48), use:

```sh
python reproduce.py ensemble field-grid --workers 4
python reproduce.py ensemble torque-grid --workers 4
python reproduce.py ensemble warm-pairs --workers 4
python reproduce.py ensemble breathing --workers 4
```

These are computation-heavy. Each writes an incremental JSONL and comparison
summary, and resumes completed record indices on restart. They compare the
new outcome labels with the recorded original labels rather than overwriting
the archived evidence. Seeded trajectories are intended to reproduce with
the tested compiler and pinned environment; stochastic results cannot be
assumed bitwise identical across standard libraries or architectures.

Additional direct entry points of the parent research project (run from
the repository root with `PYTHONPATH=.`):

```sh
# Native Spirit field pulse control of the 4 ps threshold:
PYTHONPATH=. python research/skyrmion-dynamics/flight2_field_spirit_check.py /tmp/field-control.json 6.438 4 6.454 4
# Quasistatic field continuation:
PYTHONPATH=. python research/skyrmion-dynamics/field_gate.py /tmp/field-continuation.json --size 64
# Open and periodic transport sequence in the first half of the torque movie:
PYTHONPATH=. python research/skyrmion-dynamics/flight2_torque.py /tmp/torque-traces /tmp/torque-study.json --group movie
```

The archived atlas is reproducible directly from measured outcome labels and
the frozen coefficients. The individual `atlas` replay uses the same pulse
engine and the published positive-witness core tracker, including a coarser
temporal-connectivity check. It reports new evidence independently. The full
historical multi-stage atlas selection and promotion pipeline is not exposed
as a one-command rerun: earlier verified labels are retained in
`data/atlas/warm-labels.csv`, rather than being reassigned automatically by
the later core tracker. The 60 K primary source records, audit records,
fine-cadence diagnostics, and selection plans are included in the archive.
A tracker abstention is not a physical phase and does not imply survival.

## Physical conventions

Classical unit spins on a triangular monolayer, nearest-neighbour exchange
J = 7.1 meV, interfacial DMI D = 2.272 meV, easy-axis anisotropy K = 0.497
meV per site in the `−K sz²` convention, lattice spacing a = 0.272 nm,
magnetic moment 3 μB/site, Gilbert damping α = 0.1, perpendicular +z
bias B = 4 T, and +y spin polarization. The effective parameters are inspired
by Pd/Fe/Ir(111), not a complete microscopic material parameterization.

The dynamics use the atomistic Landau–Lifshitz–Gilbert equation, with the
deterministic normalized RK4 integration in the reference C++ kernels and
Stratonovich stochastic Heun integration with fluctuation–dissipation
consistent thermal fields. The latter uses two Brownian noise substeps
at 2 fs and one at 1 fs for paired timestep comparisons. See the parent
[thermal notes](../thermal_notes.md) and [physical model](../PHYSICAL_MODEL.md)
for details. The lattice Q is calculated by oriented spin-triangle solid
angles. A periodic interior winding loss differs from an open-boundary
escape; at elevated temperature core attribution can be ambiguous.

Field and high-torque simulations are fully periodic, apart from the explicit
open strip comparisons. The four-temperature atlas is periodic longitudinally
and open transversely; pulse duration 36 ps, recovery 80 ps at 4 T. These are
finite-observation outcomes, not equilibrium phases. The dashed contours
represent fitted 50% **verified** outcome probabilities, not sharp
thermodynamic boundaries. See [attribution notes](data/atlas/attribution-method.md)
for the local prism source and boundary flux criteria.

## Data and audit

- `data/initial/`: exact relaxed periodic starting states for 48, 64, 96 sites
  per side (float64 unit spins, axes y/x/component).
- `data/movies/`: frame projections actually used in article videos; all field
  diagnostic rows in columns `time_ps, B_T, Q, area_radius_nm,
  effective_radius_nm, energy_meV, min_mz, sum_mz`. The field movie spin records
  are the cropped site vectors in the displayed 6.5 nm square at the nearest
  stored simulation frame for each video time; `indices` maps to `rows`.
  Torque and transport movies use the displayed m_z component. Torque
  `time_ps` and Q are explicit arrays or corresponding JSON trace columns.
- `data/atlas/`: one row per seed and coordinate, previously assigned and
  revised labels, deterministic brackets, model coefficients, fit diagnostics,
  cell evidence, audit methodology and 60 K summary.
- `data/trajectory-evidence.zip`: original numerical records (including pilot
  and convergence tests, field and torque grids, warm paired ensembles, the
  detailed 395-trajectory timing audit, and 60 K trajectory/audit witnesses).
  Run `python reproduce.py --output outputs/evidence extract-evidence` to
  inspect the original JSONL/JSON files. In particular, `revision6/AUDIT.md`
  describes how the narrow re-entrant boundary and delayed collapse
  windows were checked. It is supporting evidence, not an additional figure
  in the article.
- `data/SHA256SUMS`: data integrity manifest checked by `verify`.
- `scripts/`: numerics, original-core tracker, plotting and movie code;
  shared source Hamiltonian and C++ solver are in the parent project.

The article's strongest model-specific observations are the amplitude/duration
brackets, the history dependence of field-pulse erasure, and the competition
between interior collapse and edge escape at finite temperature. Nothing in
these results converts torque directly to current density or establishes a
universal skyrmion lifetime. The article addresses this particular effective
atomistic model and observation window.

## References

- Berg and Lüscher, Nucl. Phys. B **190**, 412–424 (1981),
  [lattice topological charge](https://doi.org/10.1016/0550-3213(81)90568-X).
- [Pd/Fe/Ir(111) reference](https://doi.org/10.1038/ncomms9455).
- [Lifetime of racetrack skyrmions](https://doi.org/10.1038/s41598-018-21623-3).
- [Experimental identification of two distinct skyrmion collapse mechanisms](https://doi.org/10.1038/s41567-020-01101-2).
- [Breathing mode of a skyrmion on a lattice](https://doi.org/10.1103/PhysRevB.101.014418).
- [All-optical control of bubble and skyrmion breathing](https://doi.org/10.1103/PhysRevLett.133.156701).
- [Current-driven steady motion in a narrow track](https://doi.org/10.1038/s41467-024-49976-6).

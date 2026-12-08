import { type CSSProperties, useMemo, useState } from 'react'
import { ArrowUpRight, Move3D, Waves } from 'lucide-react'

import { FieldCanvas, type FieldViewMode } from '../components/FieldCanvas'
import { ResearchGradient } from '../components/ResearchGradient'
import { ResearchSynthesis } from '../components/ResearchSynthesis'
import { ResearchInterventions } from '../components/ResearchInterventions'
import { referencesFor } from '../data/references'
import researchTheme from '../data/researchTheme.json'
import fieldBefore from '../data/research-assets/field-before.webp'
import fieldAfter from '../data/research-assets/field-after.webp'
import fieldGate from '../data/fieldGate.json'
import barrierGate from '../data/barrierGate.json'
import saddleSweep from '../data/saddleSweep.json'
import {
  deformation, protectionGrid, SAMPLE_COUNT, type GeometryExperiment,
} from '../sim/protection'
import { computeTopology } from '../sim/topology'
import './ResearchPage.css'

const paletteVariables = Object.fromEntries(Object.entries(researchTheme.dark)
  .map(([name, color]) => [`--research-${name.replaceAll('_', '-')}`, color])) as CSSProperties

const EXPERIMENTS = [
  { id: 'deform', name: 'Smooth deformation', boundary: 'Fixed boundary', control: 'Stretch factor' },
  { id: 'escape', name: 'Edge escape', boundary: 'Open boundary', control: 'Core displacement' },
] as const

const TOPICS = [
  ['Thermal rates', 'Test wider trajectories and translation-aware prefactors before predicting lifetimes.'],
  ['Calibrated current', 'Choose a material stack and validate the torque-to-current conversion.'],
  ['Combined defect and edge', 'Resolve the interacting saddles rather than extrapolating from isolated controls.'],
]

function chargeLabel(value: number) {
  return Math.abs(value) < 0.0005 ? '0.000' : value.toFixed(3).replace('-', '−')
}

function ChargeTrace({ trace, sample, experiment }: {
  trace: ReturnType<typeof computeTopology>[]
  sample: number
  experiment: GeometryExperiment
}) {
  const x = (index: number) => 34 + 266 * index / (trace.length - 1)
  const y = (q: number) => 17 - 93 * q
  const series = (key: 'solidAngleQ' | 'finiteDifferenceQ') =>
    trace.map((point, index) => `${x(index)},${y(point[key])}`).join(' ')

  return (
    <svg className="protection-trace" viewBox="0 0 314 146" role="img"
      aria-label="Lattice and finite-difference charge across the selected parameter sweep">
      {[0, -0.5, -1].map((value) => (
        <g key={value}>
          <line x1="34" x2="300" y1={y(value)} y2={y(value)} className="trace-grid" />
          <text x="27" y={y(value) + 4} textAnchor="end">{value}</text>
        </g>
      ))}
      <line x1={x(sample)} x2={x(sample)} y1="11" y2="116" className="trace-cursor" />
      <polyline points={series('solidAngleQ')} className="trace-lattice" />
      <polyline points={series('finiteDifferenceQ')} className="trace-continuum" />
      <circle cx={x(sample)} cy={y(trace[sample].solidAngleQ)} r="3.5" className="trace-marker" />
      <text x="34" y="138">{experiment === 'deform' ? '1.00×' : '0.00'}</text>
      <text x="300" y="138" textAnchor="end">
        {experiment === 'deform' ? '1.80×' : deformation('escape', 1).shift.toFixed(2)}
      </text>
    </svg>
  )
}

function ProtectionExperiment() {
  const [experiment, setExperiment] = useState<GeometryExperiment>('deform')
  const [sample, setSample] = useState(0)
  const [view, setView] = useState<FieldViewMode>('spin')
  const definition = EXPERIMENTS.find(({ id }) => id === experiment) ?? EXPERIMENTS[0]
  const fraction = sample / (SAMPLE_COUNT - 1)
  const grid = useMemo(() => protectionGrid(experiment, fraction), [experiment, fraction])
  const trace = useMemo(() => Array.from({ length: SAMPLE_COUNT }, (_, index) =>
    computeTopology(protectionGrid(experiment, index / (SAMPLE_COUNT - 1))),
  ), [experiment])
  const metrics = trace[sample]
  const densityScale = Math.max(...trace.map(({ qMin, qMax }) =>
    Math.max(Math.abs(qMin), Math.abs(qMax))),
  )
  const { stretch, shift } = deformation(experiment, fraction)
  const controlValue = experiment === 'deform' ? `${stretch.toFixed(2)}×` : `${shift.toFixed(2)}`

  return (
    <section aria-labelledby="protection-title">
      <header className="research-section-heading">
        <h2 id="protection-title">What does topology protect?</h2>
        <p>A smooth unit-spin field with a fixed, uniform boundary keeps its winding. An open edge allows winding to leave the observed region.</p>
      </header>
      <div className="protection-workspace">
        <div className="protection-viewer">
          <div className="protection-viewer-bar">
            <span>{definition.boundary}</span>
            <div className="protection-views" role="group" aria-label="Research visualization">
              <button type="button" title="3D spins" aria-label="3D spins" aria-pressed={view === 'spin'}
                onClick={() => setView('spin')}><Move3D size={17} /></button>
              <button type="button" title="Charge density" aria-label="Charge density" aria-pressed={view === 'density'}
                onClick={() => setView('density')}><Waves size={17} /></button>
            </div>
          </div>
          <FieldCanvas grid={grid} metrics={metrics} mode={view} densityScale={densityScale} fitTopView researchPalette
            cameraPreset={view === 'density' ? 'top' : 'oblique'} />
          <div className="protection-legend">
            <span>{view === 'spin' ? 'Out-of-plane spin' : 'Topological charge density'}</span>
            <span className={`research-color-key ${view === 'density' ? 'is-density' : ''}`}>
              <span>−{view === 'spin' ? '1' : densityScale.toFixed(1)}</span>
              <i aria-hidden="true" />
              <span>+{view === 'spin' ? '1' : densityScale.toFixed(1)}</span>
            </span>
          </div>
        </div>
        <div className="protection-inspector">
          <div className="protection-modes" role="group" aria-label="Geometric experiment">
            {EXPERIMENTS.map(({ id, name }) => (
              <button key={id} type="button" aria-pressed={experiment === id} onClick={() => {
                if (id !== experiment) {
                  setExperiment(id)
                  setSample(0)
                }
              }}>{name}</button>
            ))}
          </div>
          <label className="protection-slider">
            <span>{definition.control} <output>{controlValue}</output></span>
            <input type="range" min="0" max={SAMPLE_COUNT - 1} value={sample}
              aria-label={definition.control} aria-valuetext={controlValue}
              onChange={(event) => setSample(event.currentTarget.valueAsNumber)} />
          </label>
          <dl className="protection-readouts">
            <div><dt>Lattice Q</dt><dd>{chargeLabel(metrics.solidAngleQ)}</dd></div>
            <div><dt>Finite-difference Q</dt><dd>{chargeLabel(metrics.finiteDifferenceQ)}</dd></div>
          </dl>
          <ChargeTrace trace={trace} sample={sample} experiment={experiment} />
          <p className="protection-caption">
            {experiment === 'deform'
              ? 'One axis stretches as the other contracts. The far field stays fixed.'
              : 'The texture crosses the right edge. The finite-difference integral also omits the outermost sites.'}
          </p>
        </div>
      </div>
      <p className="protection-note">
        Analytic fields on an {grid.size} × {grid.size} square grid. The sweep coordinate is geometric, with no physical time scale.
        <a href="#/methodology"> Charge definitions <ArrowUpRight size={13} /></a>
      </p>
    </section>
  )
}

const SOURCES = referencesFor(['nepal2019', 'gungordu2016', 'raeliarijaona2018', 'sandhoefner2021'])

function FieldStability() {
  const [lower, upper] = fieldGate.bounds_T

  return (
    <section className="research-field-gate" aria-labelledby="field-gate-title">
      <div className="field-gate-caption">Atomistic result · zero temperature</div>
      <h2 id="field-gate-title">What happens as the field rises?</h2>
      <p>
        Follow a relaxed skyrmion through increasing perpendicular fields. In the
        nearest-neighbor reference model, these two fields bracket different relaxation outcomes
        on {fieldGate.sizes.map((size) => `${size}²`).join(', ')} periodic lattices.
      </p>
      <dl className="field-gate-bounds">
        <div><dt>Skyrmion retained</dt><dd>{lower} T <small>Q = −1</small></dd></div>
        <div><dt>Relaxed to uniform</dt><dd>{upper} T <small>Q = 0</small></dd></div>
      </dl>
      <p>
        <strong>How the field gets there matters.</strong> An abrupt step from{' '}
        {fieldGate.pulse.initial_T} T to {fieldGate.pulse.target_T} T erased winding between{' '}
        {fieldGate.pulse.loss_interval_ps.join(' and ')} ps, even though a skyrmion relaxed
        at {fieldGate.pulse.target_T} T survived. Three integration steps gave the same coarse bracket.
        A separate 96 × 96 replay isolated the same single atomic triangle at 1.670–1.675 ps.
        <a className="research-pilot-methods" href="https://github.com/rnepal2/spin-textures/blob/feature/skyrmion-research/research/skyrmion-dynamics/FIELD_FILM.md"
          target="_blank" rel="noreferrer"> Time-resolved movie methods <ArrowUpRight size={13}/></a>
      </p>
      <figure className="research-frame-pair">
        <div>
          <a href={fieldBefore} target="_blank" rel="noreferrer" aria-label="Enlarge the frame before winding changes">
            <img src={fieldBefore} width="1040" height="585" loading="lazy"
              alt="At 1.670 picoseconds, Q is minus one. The inset outlines the triangle where winding changes." />
          </a>
          <a href={fieldAfter} target="_blank" rel="noreferrer" aria-label="Enlarge the frame after winding changes">
            <img src={fieldAfter} width="1040" height="585" loading="lazy"
              alt="At 1.675 picoseconds, Q is zero. The inset shows the same three spins after the event." />
          </a>
        </div>
        <figcaption>Two saved frames, 5 fs apart. The inset follows the same atomic triangle in both.</figcaption>
      </figure>
      <p className="protection-note">
        This is a numerical bracket for one model and continuation protocol, not a
        measured switching field or a timed pulse threshold.
        <a href="https://github.com/rnepal2/spin-textures/blob/feature/skyrmion-research/research/skyrmion-dynamics/FIELD_GATE.md"
          target="_blank" rel="noreferrer"> Model and reproducibility <ArrowUpRight size={13} /></a>
      </p>
    </section>
  )
}

function BarrierStudy() {
  const [collapse, escape] = barrierGate.routes
  const x = (fraction: number) => 49 + 300 * fraction
  const y = (energy: number) => 14 + (45 - energy) * 1.22
  return (
    <section className="research-field-gate" aria-labelledby="barrier-study-title">
      <div className="field-gate-caption">Energy barriers · same relaxed starting state</div>
      <h2 id="barrier-study-title">Two ways to erase a skyrmion</h2>
      <p>
        At {barrierGate.B_T} T in a {barrierGate.nx} × {barrierGate.ny} triangular strip,
        winding can leave through an open edge or disappear at a single triangle in the
        interior. The two routes start from the same relaxed skyrmion, but they cost different
        amounts of energy.
      </p>
      <dl className="field-gate-bounds">
        <div><dt>Interior collapse</dt><dd>{collapse.barrier_meV.toFixed(1)} meV</dd></div>
        <div><dt>Edge escape</dt><dd>{escape.barrier_meV.toFixed(1)} meV</dd></div>
      </dl>
      <svg className="barrier-profile" viewBox="0 0 365 175" role="img"
        aria-label="Energy profiles: the escape path peaks lower than interior collapse. The horizontal axis is distance along the path, not time.">
        {[40, 20, 0, -20, -40].map((e) => (
          <g key={e}>
            <line x1={x(0)} x2={x(1)} y1={y(e)} y2={y(e)} className="trace-grid" />
            <text x="41" y={y(e) + 4} textAnchor="end">{e}</text>
          </g>
        ))}
        <text x="17" y="12">meV</text>
        {[collapse, escape].map((route, i) => (
          <polyline key={route.route} className={i === 0 ? 'barrier-collapse' : 'barrier-escape'}
            points={route.images.map(([fraction, energy]) => `${x(fraction)},${y(energy)}`).join(' ')} />
        ))}
        <text x="199" y="162" textAnchor="middle">Normalized path distance, not time</text>
      </svg>
      <p className="protection-note">
        The curves connect calculated configurations. These are two validated barriers in
        one model, not lifetimes or a proof that either route always wins.
        <a href="https://github.com/rnepal2/spin-textures/blob/feature/skyrmion-research/research/skyrmion-dynamics/BARRIER_GATE.md"
          target="_blank" rel="noreferrer"> Methods and convergence <ArrowUpRight size={13} /></a>
      </p>
    </section>
  )
}

function FieldBarrierCrossover() {
  const [low, high] = saddleSweep.bracket_T
  const rows = saddleSweep.rows
  const end = rows[rows.length - 1][0]
  const x = (f: number) => 40 + 305 * (f - 4) / (end - 4)
  const y = (e: number) => 125 - 2.65 * e
  return (
    <section className="research-field-gate" aria-labelledby="field-barrier-title">
      <div className="field-gate-caption">Energy barriers · perpendicular field</div>
      <h2 id="field-barrier-title">The cheaper route can flip</h2>
      <p>
        At {low} T, edge escape still costs less. At {high} T, interior collapse costs less.
        The starting skyrmion and the two saddles were followed as the field changed.
      </p>
      <svg className="barrier-profile" viewBox="0 0 365 176" role="img"
        aria-label={`Interior collapse and edge escape activation barriers cross between ${low} and ${high} tesla; this is not a crossover in rates.`}>
        <rect x={x(low)} y="13" width={x(high) - x(low)} height="112" className="barrier-crossover-band" />
        {[0,10,20,30,40].map((e) => (
          <g key={e}>
            <line x1={x(4)} x2={x(end)} y1={y(e)} y2={y(e)} className="trace-grid"/>
            <text x="35" y={y(e) + 4} textAnchor="end">{e}</text>
          </g>
        ))}
        <text x="21" y="12">meV</text>
        {[4, (4+end)/2, end].map((f) => (
          <text key={f} x={x(f)} y="142" textAnchor="middle">{f.toFixed(2).replace(/\.?0+$/, '')} T</text>
        ))}
        {[1, 2].map((column) => (
          <g key={column} className={column === 1 ? 'barrier-collapse' : 'barrier-escape'}>
            <polyline points={rows.map((row) => `${x(row[0])},${y(row[column])}`).join(' ')}/>
            {rows.map((row) => <circle key={row[0]} cx={x(row[0])} cy={y(row[column])} r="2.3"/>)}
          </g>
        ))}
        <g><line x1="43" x2="63" y1="163" y2="163" className="barrier-collapse"/><text x="69" y="167">Interior collapse</text></g>
        <g><line x1="197" x2="217" y1="163" y2="163" className="barrier-escape"/><text x="223" y="167">Edge escape</text></g>
      </svg>
      <p className="protection-note">
        This bracket applies to the two tracked pathways in the reference strip. It does not
        say when either becomes faster at a given temperature.
        <a href="https://github.com/rnepal2/spin-textures/blob/feature/skyrmion-research/research/skyrmion-dynamics/SADDLE_SWEEP.md"
          target="_blank" rel="noreferrer"> Validation <ArrowUpRight size={13}/></a>
      </p>
    </section>
  )
}

export function ResearchPage() {
  return (
    <div className="research-page" style={paletteVariables}>
      <header className="research-heading">
        <div className="field-gate-caption">Spin Textures · Research atlas</div>
        <h1>Stability and Dynamics of Magnetic Skyrmions</h1>
        <p>How spin textures keep their winding, how they disappear, and what determines how long they survive.</p>
      </header>
      <ProtectionExperiment />
      <section className="research-concepts" aria-label="Three meanings of stability">
        <div><h3>Topological protection</h3><p>Conservation of winding under smooth, fixed-boundary deformation.</p></div>
        <div><h3>Energetic stability</h3><p>The energy barrier along an available path out of a metastable state.</p></div>
        <div><h3>Dynamical stability</h3><p>Survival under a given perturbation over a specified time.</p></div>
      </section>
      <ResearchSynthesis />
      <details className="research-detailed-results">
        <summary>Detailed models, convergence checks and additional experiments</summary>
        <div className="research-detailed-stack">
          <FieldStability />
          <BarrierStudy />
          <FieldBarrierCrossover />
          <ResearchInterventions />
          <ResearchGradient />
        </div>
      </details>
      <section className="research-lower" aria-labelledby="research-program-title">
        <div>
          <h2 id="research-program-title">What remains to test</h2>
          <p>A lattice-scale event can change the discrete winding when the local spin interpolation becomes ambiguous. The remaining experiments ask how competing pathways, temperature, and driving change the chances of that event.</p>
          <ul className="research-topics">
            {TOPICS.map(([name, detail]) => <li key={name}><strong>{name}</strong><span>{detail}</span></li>)}
          </ul>
        </div>
        <div>
          <h2>Dissertation and papers</h2>
          <p>
            The <a href="https://arxiv.org/pdf/1510.04262#page=5" target="_blank" rel="noreferrer">
              published phase diagrams
            </a> compare equilibrium states as anisotropy and field vary. The field-collapse study
            asks how far a single metastable texture persists.
          </p>
          <ul className="research-sources">
            {SOURCES.map((source) => (
              <li key={source.href}>
                <a href={source.href} target="_blank" rel="noreferrer">
                  <span><strong>{source.title}</strong><small>{source.authors} · {source.venue}</small></span>
                  <ArrowUpRight size={15} />
                </a>
              </li>
            ))}
          </ul>
        </div>
      </section>
    </div>
  )
}

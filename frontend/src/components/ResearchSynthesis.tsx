import { useState } from 'react'
import mechanisms from '../data/research-synthesis/figure-1-winding.svg'
import stability from '../data/research-synthesis/figure-2-stability.svg'
import motion from '../data/research-synthesis/figure-3-motion.svg'
import phase from '../data/research-synthesis/rashba-candidate-map.svg'
import './ResearchSynthesis.css'

const results = [
  {
    key: 'winding', label: 'Winding', title: 'What topology protects',
    image: mechanisms,
    alt: 'Spin maps and charge traces: charge jumps in the interior; with an open edge, charge leaves the region.',
    caption: 'A perpendicular field pulse erases winding inside a periodic sample. In the separate open-strip example, torque pushes the texture across the edge and outward flux accounts for the winding loss. These are different drives, not a comparison of rates.',
  },
  {
    key: 'survival', label: 'Survival', title: 'How field and heat change survival',
    image: stability,
    alt: 'Field-pulse loss brackets at zero kelvin, and interior-loss fractions at 20 K for 18 and 36 picoseconds.',
    caption: 'At 0 K, stronger rectangular pulses need less time to erase winding in this protocol. At 20 K and 7 T, loss rises from 24 of 40 trajectories at 18 ps to 32 of 40 at 36 ps. The same trajectories are counted at both times. These are time-dependent outcomes, not equilibrium or lifetime measurements.',
  },
  {
    key: 'motion', label: 'Motion', title: 'Motion does not require winding loss',
    image: motion,
    alt: 'Oblique motion under spin torque and measured hotward core drift under two temperature profiles.',
    caption: 'A damping-like spin torque moves the skyrmion obliquely in the periodic model. Reversing a temperature gradient reverses the longitudinal drift component. Both examples keep their winding. Torque is expressed as an equivalent field, not electric current density.',
  },
] as const

export function ResearchSynthesis() {
  const [selected, setSelected] = useState<(typeof results)[number]['key']>('winding')
  const result = results.find(({ key }) => key === selected) ?? results[0]
  return (
    <div className="research-synthesis">
      <section className="synthesis-chapter" aria-labelledby="results-synthesis">
        <header>
          <div className="field-gate-caption">Simulation results · atomistic model</div>
          <h2 id="results-synthesis">How strong is topological protection?</h2>
          <p>Winding survives smooth deformation. A spin texture can still unwind locally or leave through an edge. Which happens depends on the drive, the boundary and how long you watch.</p>
        </header>
        <div className="synthesis-controls" role="group" aria-label="Simulation result">
          {results.map(({ key, label }) =>
            <button key={key} type="button" aria-pressed={key === selected}
              aria-controls="synthesis-figure" onClick={() => setSelected(key)}>{label}</button>)}
        </div>
        <figure id="synthesis-figure" aria-labelledby="synthesis-figure-title">
          <h3 id="synthesis-figure-title">{result.title}</h3>
          <a href={result.image} target="_blank" rel="noreferrer" aria-label={'Open full-size figure: ' + result.title}>
            <img src={result.image} alt={result.alt} />
          </a>
          <figcaption>{result.caption}</figcaption>
        </figure>
        {selected === 'winding' && (
          <details>
            <summary>Watch interior collapse and edge escape</summary>
            <video controls preload="none" playsInline aria-label="Side-by-side simulation replay with elapsed time and topological charge"
              src={import.meta.env.BASE_URL + 'research-media/winding-loss.mp4'} />
            <p>Each replay shows its own elapsed time and charge. The time axes and drives are different.</p>
          </details>
        )}
      </section>
      <section className="synthesis-chapter" aria-labelledby="equilibrium-synthesis">
        <header>
          <div className="field-gate-caption">Equilibrium · continuum model · 0 K</div>
          <h2 id="equilibrium-synthesis">Which pattern is preferred at equilibrium?</h2>
          <p>This is a different question from whether one skyrmion survives. The continuum calculation compares periodic textures at specified anisotropy and field. The axes are dimensionless and do not convert to the atomistic tests above.</p>
        </header>
        <figure>
          <a href={phase} target="_blank" rel="noreferrer" aria-label="Open full-size pure Rashba candidate map">
            <img loading="lazy" src={phase} alt="Lowest-energy tested pure Rashba candidates on an anisotropy and field grid." />
          </a>
          <figcaption>Pure Rashba model. Each mark represents a computed field and anisotropy. This is a comparison of the states tested, not a proof of the global ground state. Faint shading marks where a uniform state is guaranteed by an energy bound, not a fitted transition. No boundary is drawn through unsampled or unresolved points.</figcaption>
        </figure>
        <details>
          <summary>Published diagrams and reproduction scope</summary>
          <p><a href="https://arxiv.org/pdf/1510.04262#page=5">Pure Rashba (Fig. 3)</a> · <a href="https://arxiv.org/pdf/1510.04262#page=6">Mixed DMI (Fig. 6)</a> · <a href="https://arxiv.org/pdf/1510.04262#page=6">Tilted DMI (Fig. 9)</a></p>
          <p>On the <i>a</i> = 1.50 cut, the lowest checked candidate changes from spiral to square, then triangular. The square-to-triangular crossing is bracketed by <i>h</i> = 1.575 and 1.600. These brackets are local, not a fitted phase line.</p>
          <p>The numerical map above covers only pure Rashba. For the 5:1 Rashba–Dresselhaus case, one tested point still disagrees with the published square ordering. The tilted case reproduces a triangular candidate at the published example in Fig. 10, not a reproduced boundary.</p>
          <p><a href="https://github.com/rnepal2/spin-textures/tree/feature/skyrmion-research/research/skyrmion-dynamics">Open the model, validation and simulation data</a></p>
        </details>
      </section>
    </div>
  )
}

import { ArrowUpRight } from 'lucide-react'
import pilots from '../data/researchPilots.json'

const variants = [
  { label: 'Hotter toward +y', column: 3, className: 'gradient-plus' },
  { label: 'Uniform bath', column: 2, className: 'gradient-uniform' },
  { label: 'Hotter toward −y', column: 1, className: 'gradient-minus' },
]

export function ResearchGradient() {
  const g = pilots.gradient
  const x = (time: number) => 48 + 280 * time / g.duration_ps
  const y = (nm: number) => 101 - 53 * nm
  return (
    <section className="research-field-gate" aria-labelledby="gradient-title">
      <div className="field-gate-caption">Temperature differences · paired pilot</div>
      <h2 id="gradient-title">A temperature gradient can move the swirl</h2>
      <p>
        The same {g.n} noise seeds ran in opposite gradients and a uniform bath.
        Reversing the warm side reversed the drift along the gradient. Winding was
        retained in the {g.duration_ps} ps observation.
      </p>
      <svg className="barrier-profile research-gradient" viewBox="0 0 355 213" role="img"
        aria-label="Mean displacement versus elapsed time. Reversing the thermal gradient reverses the drift along it.">
        {[-1, -0.5, 0, 0.5, 1].map((n) => (
          <g key={n}>
            <line x1={x(0)} x2={x(g.duration_ps)} y1={y(n)} y2={y(n)} className="trace-grid"/>
            <text x={x(0)-6} y={y(n)+4} textAnchor="end">{n}</text>
          </g>
        ))}
        {variants.map(({label,column,className}) => (
          <polyline key={label} className={className}
            points={g.trace.map((r) => `${x(r[0])},${y(r[column])}`).join(' ')}/>
        ))}
        <text x="12" y="21">Δy (nm)</text>
        {[0,8,16,24,32].map((t) => <text key={t} x={x(t)} y="179" textAnchor="middle">{t}</text>)}
        <text x={x(16)} y="194" textAnchor="middle">Elapsed simulation time (ps)</text>
      </svg>
      <ul className="research-gradient-key" aria-label="Temperature protocols">
        {variants.map(({label,className}) => <li key={label}><i className={className} aria-hidden="true"/>{label}</li>)}
      </ul>
      <p>
        After {g.duration_ps} ps the paired estimate was <strong>{g.hotward_nm.toFixed(2)} nm
        toward the hotter side</strong> (95% interval {g.ci95_hotward_nm.map((n) => n.toFixed(2)).join('–')} nm).
        The transverse component was not resolved.
      </p>
      <p className="protection-note">
        This uses prescribed local baths at mean {g.mean_T_K} K in a {g.shape.join(' × ')} periodic
        model, with a steep initial slope of {g.slope.toFixed(1)} K/nm, not calibrated heat transport.
        <a href="https://github.com/rnepal2/spin-textures/blob/feature/skyrmion-research/research/skyrmion-dynamics/gradient_notes.md"
          target="_blank" rel="noreferrer"> Gradient methods <ArrowUpRight size={13}/></a>
      </p>
    </section>
  )
}

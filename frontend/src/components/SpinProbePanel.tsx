import { Crosshair, ScanLine } from 'lucide-react'

import type { ProfilePoint, SpinProbe } from '../sim/probe'

type SpinProbePanelProps = {
  probe: SpinProbe
  profile: ProfilePoint[]
  enabled: boolean
  onEnable: () => void
}

function signed(value: number, digits = 3) {
  if (Math.abs(value) < 10 ** -digits) return (0).toFixed(digits)
  return value.toFixed(digits)
}

function ProfilePlot({ points, probe }: { points: ProfilePoint[]; probe: SpinProbe }) {
  const width = 320
  const height = 150
  const padX = 18
  const padY = 20
  const minX = points[0]?.coordinate ?? -1
  const maxX = points.at(-1)?.coordinate ?? 1
  const maxQ = Math.max(1e-6, ...points.map((point) => Math.abs(point.qDensity)))
  const xFor = (value: number) =>
    padX + ((value - minX) / Math.max(1e-9, maxX - minX)) * (width - padX * 2)
  const yForMz = (value: number) => padY + ((1 - value) / 2) * (height - padY * 2)
  const yForQ = (value: number) =>
    height / 2 - (value / maxQ) * ((height - padY * 2) / 2)
  const mzPath = points.map((point) => `${xFor(point.coordinate)},${yForMz(point.mz)}`).join(' ')
  const qPath = points.map((point) => `${xFor(point.coordinate)},${yForQ(point.qDensity)}`).join(' ')

  return (
    <div className="probe-profile" role="img" aria-label="Horizontal line profile through selected lattice site">
      <div className="probe-section-heading">
        <ScanLine size={15} />
        <span>Horizontal section at y={signed(probe.y, 2)}</span>
      </div>
      <svg viewBox={`0 0 ${width} ${height}`} preserveAspectRatio="none">
        <line className="profile-axis" x1={padX} x2={width - padX} y1={height / 2} y2={height / 2} />
        <line
          className="profile-cursor"
          x1={xFor(probe.x)}
          x2={xFor(probe.x)}
          y1={padY}
          y2={height - padY}
        />
        <polyline className="profile-mz" points={mzPath} />
        <polyline className="profile-q" points={qPath} />
      </svg>
      <div className="profile-legend">
        <span><i className="mz" />m<sub>z</sub></span>
        <span><i className="q" />q normalized to local range</span>
      </div>
    </div>
  )
}

export function SpinProbePanel({ probe, profile, enabled, onEnable }: SpinProbePanelProps) {
  return (
    <div className="probe-panel">
      <div className="probe-intro">
        <div>
          <span className="inspector-kicker">local field probe</span>
          <strong>Site [{probe.i}, {probe.j}]</strong>
          <small>x={signed(probe.x, 3)} · y={signed(probe.y, 3)}</small>
        </div>
        <button className={enabled ? 'probe-toggle active' : 'probe-toggle'} type="button" onClick={onEnable}>
          <Crosshair size={15} />
          {enabled ? 'Probe active' : 'Pick a site'}
        </button>
      </div>

      <dl className="probe-vector-grid">
        <div><dt>m<sub>x</sub></dt><dd>{signed(probe.spin.nx)}</dd></div>
        <div><dt>m<sub>y</sub></dt><dd>{signed(probe.spin.ny)}</dd></div>
        <div><dt>m<sub>z</sub></dt><dd>{signed(probe.spin.nz)}</dd></div>
        <div><dt>θ</dt><dd>{(probe.theta / Math.PI).toFixed(3)}π</dd></div>
        <div><dt>φ</dt><dd>{(probe.phi / Math.PI).toFixed(3)}π</dd></div>
        <div><dt>q(x,y)</dt><dd>{probe.qDensity.toExponential(2)}</dd></div>
      </dl>

      <div className="probe-local-terms">
        <div><span>Mean neighbor angle</span><strong>{(probe.meanNeighborAngle * 180 / Math.PI).toFixed(2)}°</strong></div>
        <div><span>Maximum neighbor angle</span><strong>{(probe.maxNeighborAngle * 180 / Math.PI).toFixed(2)}°</strong></div>
        <div><span>Exchange roughness</span><strong>{probe.exchangeRoughness.toExponential(2)}</strong></div>
        <div><span>Easy-axis departure</span><strong>{probe.easyAxisCost.toFixed(3)}</strong></div>
        <div><span>Interfacial DMI density</span><strong>{signed(probe.interfacialDmi)}</strong></div>
        <div><span>Bulk DMI density</span><strong>{signed(probe.bulkDmi)}</strong></div>
      </div>

      <ProfilePlot points={profile} probe={probe} />
      <p className="probe-caveat">
        Local terms are dimensionless lattice diagnostics evaluated on the displayed ansatz; they are not material-calibrated energy densities.
      </p>
    </div>
  )
}

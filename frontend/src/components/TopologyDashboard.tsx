import { AlertTriangle, CheckCircle2, Sigma, Waves } from 'lucide-react'

import type { SpinGrid, TextureMeta, TextureParams, TopologyMetrics } from '../types'
import { computeResearchObservables } from '../sim/observables'

type TopologyDashboardProps = {
  meta: TextureMeta
  grid: SpinGrid
  metrics: TopologyMetrics
  params: TextureParams
}

function formatQ(value: number) {
  const abs = Math.abs(value)
  if (abs < 0.004) return '0.000'
  return value.toFixed(3)
}

function topologyContract(metrics: TopologyMetrics, params: TextureParams) {
  if (metrics.maxNeighborAngle > 1.15 || params.noise > 0.3) {
    return {
      label: 'singularity risk',
      detail: 'Large local spin jumps make the discrete charge less trustworthy.',
      tone: 'danger',
    }
  }
  if (metrics.boundaryCoherence < 0.78) {
    return {
      label: 'boundary changed',
      detail: 'The edge spins are no longer close to one shared boundary value.',
      tone: 'warn',
    }
  }
  return {
    label: 'topology preserved',
    detail: 'The field is smooth enough and the boundary remains coherent.',
    tone: 'good',
  }
}

export function TopologyDashboard({ meta, grid, metrics, params }: TopologyDashboardProps) {
  const contract = topologyContract(metrics, params)
  const q = metrics.solidAngleQ
  const helicityPi = params.helicity / Math.PI
  const observables = computeResearchObservables(meta.id, grid, metrics, params)

  return (
    <div className="topology-dashboard">
      <div className="q-card">
        <div className="q-symbol">
          <Sigma size={22} />
          <span>total winding</span>
        </div>
        <strong>{formatQ(q)}</strong>
        <p>
          finite diff {formatQ(metrics.finiteDifferenceQ)} · expected {meta.expectedCharge}
        </p>
      </div>

      <div className={`contract ${contract.tone}`}>
        {contract.tone === 'good' ? <CheckCircle2 size={18} /> : <AlertTriangle size={18} />}
        <div>
          <strong>{contract.label}</strong>
          <span>{contract.detail}</span>
        </div>
      </div>

      <div className="metric-grid">
        <div>
          <span>Class</span>
          <strong>{meta.chargeClass}</strong>
        </div>
        <div>
          <span>Boundary</span>
          <strong>{meta.boundary}</strong>
        </div>
        <div>
          <span>Core polarity p</span>
          <strong>{params.polarity > 0 ? '+z' : '-z'}</strong>
        </div>
        <div>
          <span>Vorticity</span>
          <strong>{params.vorticity}</strong>
        </div>
        <div>
          <span>Helicity</span>
          <strong>{helicityPi.toFixed(2)}π</strong>
        </div>
        <div>
          <span>Boundary coherence</span>
          <strong>{(metrics.boundaryCoherence * 100).toFixed(0)}%</strong>
        </div>
      </div>

      <div className="research-readouts">
        <div>
          <span>Emergent electrodynamics</span>
          <strong>Φ<sub>em</sub>/Φ<sub>0</sub> = {observables.emergentFluxQuanta.toFixed(3)}</strong>
          <small>
            G<sub>z</sub>/(M<sub>s</sub>t/γ) = {observables.gyrovectorZ.toFixed(2)} · Hall sign{' '}
            {observables.topologicalHallProxy}
          </small>
        </div>
        <div>
          <span>Numerical adequacy</span>
          <strong>{observables.resolutionStatus}</strong>
          <small>
            ΔQ = {observables.qMismatch.toFixed(3)} · max neighbor angle{' '}
            {observables.maxNeighborDeg.toFixed(1)}°
          </small>
        </div>
        <div>
          <span>Micromagnetic symmetry</span>
          <strong>{observables.helicityClass}</strong>
          <small>{observables.dmiCompatibility}</small>
        </div>
      </div>

      <div className="density-scale">
        <div className="scale-title">
          <Waves size={16} />
          <span>q(x,y) scale</span>
        </div>
        <div className="density-bar" />
        <div className="scale-labels">
          <span>{metrics.qMin.toExponential(1)}</span>
          <span>0</span>
          <span>{metrics.qMax.toExponential(1)}</span>
        </div>
      </div>
    </div>
  )
}

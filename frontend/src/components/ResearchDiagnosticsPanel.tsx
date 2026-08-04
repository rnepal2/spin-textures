import { useMemo } from 'react'
import {
  Atom,
  BookMarked,
  CheckCircle2,
  Download,
  FileJson,
  Sigma,
  Table2,
  TriangleAlert,
} from 'lucide-react'

import type { SpinGrid, TextureId, TextureMeta, TextureParams, TopologyMetrics } from '../types'
import { referencesFor } from '../data/references'
import { computeResearchDiagnostics, type SweepPoint } from '../sim/diagnostics'
import { buildFieldCsv, buildStateJson, downloadText } from '../sim/exporters'

type ResearchDiagnosticsPanelProps = {
  kind: TextureId
  grid: SpinGrid
  meta: TextureMeta
  metrics: TopologyMetrics
  params: TextureParams
}

function formatQ(value: number) {
  if (Math.abs(value) < 0.004) return '0.000'
  return value.toFixed(3)
}

function LineChart({
  label,
  points,
  referenceQ,
}: {
  label: string
  points: SweepPoint[]
  referenceQ: number
}) {
  const width = 360
  const height = 128
  const pad = 20
  const maxDelta = Math.max(0.04, ...points.map((point) => Math.abs(point.q - referenceQ)))
  const minY = referenceQ - maxDelta * 1.18
  const maxY = referenceQ + maxDelta * 1.18
  const minX = Math.min(...points.map((point) => point.value))
  const maxX = Math.max(...points.map((point) => point.value))
  const xFor = (value: number) =>
    pad + ((value - minX) / Math.max(1e-9, maxX - minX)) * (width - pad * 2)
  const yFor = (value: number) =>
    height - pad - ((value - minY) / Math.max(1e-9, maxY - minY)) * (height - pad * 2)
  const path = points.map((point) => `${xFor(point.value)},${yFor(point.q)}`).join(' ')
  const referenceY = yFor(referenceQ)

  return (
    <div className="diagnostic-chart" role="img" aria-label={label}>
      <svg viewBox={`0 0 ${width} ${height}`} preserveAspectRatio="none">
        <line className="chart-grid" x1={pad} x2={width - pad} y1={referenceY} y2={referenceY} />
        <polyline className="chart-line" points={path} />
        {points.map((point) => (
          <circle
            className={point.stable ? 'stable' : 'unstable'}
            cx={xFor(point.value)}
            cy={yFor(point.q)}
            key={`${label}-${point.label}`}
            r="3.8"
          />
        ))}
      </svg>
      <div className="chart-axis-labels">
        <span>{points[0]?.label}</span>
        <strong>Q ref {formatQ(referenceQ)}</strong>
        <span>{points.at(-1)?.label}</span>
      </div>
    </div>
  )
}

export function ResearchDiagnosticsPanel({
  kind,
  grid,
  meta,
  metrics,
  params,
}: ResearchDiagnosticsPanelProps) {
  const diagnostics = useMemo(
    () => computeResearchDiagnostics(kind, grid, params, metrics),
    [grid, kind, metrics, params],
  )
  const references = referencesFor(meta.references)
  const mostConverged = diagnostics.convergence.at(-1)
  const noiseLimit = diagnostics.noiseSweep.find((point) => !point.stable)
  const noiseLabel = noiseLimit ? `< ${noiseLimit.label}` : diagnostics.noiseSweep.at(-1)?.label
  const slug = meta.id.replace(/[^a-z0-9-]/g, '-')

  const exportState = () => {
    downloadText(
      `spin-atlas-${slug}-state.json`,
      'application/json',
      buildStateJson(kind, meta, params, grid, metrics, diagnostics),
    )
  }

  const exportField = () => {
    downloadText(
      `spin-atlas-${slug}-field.csv`,
      'text/csv',
      buildFieldCsv(grid, metrics),
    )
  }
  const energyScale = Math.max(
    diagnostics.energy.exchange,
    diagnostics.energy.perpendicularAnisotropy,
    Math.abs(diagnostics.energy.interfacialDmi),
    Math.abs(diagnostics.energy.bulkDmi),
    1e-6,
  )

  return (
    <div className="research-panel-layout">
      <section className="diagnostic-block convergence-block">
        <div className="diagnostic-title">
          <Sigma size={17} />
          <div>
            <span>Mesh convergence</span>
            <strong>{mostConverged ? `N=${mostConverged.size}, Q ${formatQ(mostConverged.q)}` : 'not available'}</strong>
          </div>
        </div>
        <table>
          <thead>
            <tr>
              <th>N</th>
              <th>Q</th>
              <th>|Q−Q<sub>FD</sub>|</th>
              <th>max Δθ</th>
            </tr>
          </thead>
          <tbody>
            {diagnostics.convergence.map((row) => (
              <tr key={row.size}>
                <td>{row.size}</td>
                <td>{formatQ(row.q)}</td>
                <td>{row.qMismatch.toFixed(3)}</td>
                <td>{row.maxNeighborDeg.toFixed(1)}°</td>
              </tr>
            ))}
          </tbody>
        </table>
      </section>

      <section className="diagnostic-block">
        <div className="diagnostic-title">
          <CheckCircle2 size={17} />
          <div>
            <span>Ellipticity robustness</span>
            <strong>
              {diagnostics.stableEllipticityCount}/{diagnostics.ellipticitySweep.length} sweeps stable
            </strong>
          </div>
        </div>
        <LineChart
          label="Topological charge under ellipticity deformation"
          points={diagnostics.ellipticitySweep}
          referenceQ={diagnostics.referenceQ}
        />
      </section>

      <section className="diagnostic-block">
        <div className="diagnostic-title">
          <TriangleAlert size={17} />
          <div>
            <span>Noise margin</span>
            <strong>stable noise {noiseLabel}</strong>
          </div>
        </div>
        <LineChart
          label="Topological charge under deterministic spin noise"
          points={diagnostics.noiseSweep}
          referenceQ={diagnostics.referenceQ}
        />
      </section>

      <section className="diagnostic-block energy-block">
        <div className="diagnostic-title">
          <Atom size={17} />
          <div>
            <span>Energy proxy</span>
            <strong>{diagnostics.energy.preferredDmi}</strong>
          </div>
        </div>
        <div className="energy-bars">
          {[
            ['Exchange', diagnostics.energy.exchange],
            ['Anisotropy', diagnostics.energy.perpendicularAnisotropy],
            ['DMI int.', diagnostics.energy.interfacialDmi],
            ['DMI bulk', diagnostics.energy.bulkDmi],
          ].map(([label, value]) => {
            const numeric = Number(value)
            const width = `${Math.min(100, (Math.abs(numeric) / energyScale) * 100)}%`
            return (
              <div className="energy-row" key={label}>
                <span>{label}</span>
                <div className="energy-track">
                  <div className={numeric < 0 ? 'negative' : 'positive'} style={{ width }} />
                </div>
                <strong>{numeric.toFixed(2)}</strong>
              </div>
            )
          })}
        </div>
      </section>

      <section className="diagnostic-block provenance-block">
        <div className="diagnostic-title">
          <BookMarked size={17} />
          <div>
            <span>Model provenance</span>
            <strong>{references.length} cited sources</strong>
          </div>
        </div>
        <div className="source-chip-list">
          {references.map((reference) => (
            <a href={reference.href} key={reference.href} target="_blank" rel="noreferrer">
              <span>{reference.authors}</span>
              <strong>{reference.venue}</strong>
              <small>{reference.note}</small>
            </a>
          ))}
        </div>
      </section>

      <section className="diagnostic-block export-block">
        <div className="diagnostic-title">
          <Download size={17} />
          <div>
            <span>Reproducibility export</span>
            <strong>{grid.size}×{grid.size} lattice</strong>
          </div>
        </div>
        <div className="export-actions">
          <button type="button" onClick={exportState}>
            <FileJson size={15} />
            State JSON
          </button>
          <button type="button" onClick={exportField}>
            <Table2 size={15} />
            Field CSV
          </button>
        </div>
        <dl className="export-summary">
          <div>
            <dt>Rows</dt>
            <dd>{grid.size * grid.size}</dd>
          </div>
          <div>
            <dt>Columns</dt>
            <dd>x, y, n, q</dd>
          </div>
        </dl>
      </section>

      <p className="research-caption">
        Diagnostics and exports are recomputed from the current ansatz parameters. They test grid
        refinement and controlled perturbations; they do not replace a micromagnetic stability
        calculation.
      </p>
    </div>
  )
}

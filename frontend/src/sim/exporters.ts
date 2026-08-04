import type { SpinGrid, TextureId, TextureMeta, TextureParams, TopologyMetrics } from '../types'
import type { ResearchDiagnostics } from './diagnostics'

type ExportPayload = {
  diagnostics: ResearchDiagnostics
  generatedAt: string
  grid: {
    extent: number
    size: number
    spacing: number
  }
  metrics: Omit<TopologyMetrics, 'density'>
  model: {
    boundary: string
    chargeClass: string
    expectedCharge: string
    id: TextureId
    name: string
    references: string[]
  }
  params: TextureParams
  schemaVersion: 1
}

function coordinates(grid: SpinGrid, i: number, j: number) {
  const spacing = (2 * grid.extent) / (grid.size - 1)
  return {
    spacing,
    x: -grid.extent + i * spacing,
    y: -grid.extent + j * spacing,
  }
}

function serializeNumber(value: number) {
  if (!Number.isFinite(value)) return ''
  return value.toPrecision(10)
}

function buildExportPayload(
  kind: TextureId,
  meta: TextureMeta,
  params: TextureParams,
  grid: SpinGrid,
  metrics: TopologyMetrics,
  diagnostics: ResearchDiagnostics,
): ExportPayload {
  const spacing = (2 * grid.extent) / (grid.size - 1)

  return {
    diagnostics,
    generatedAt: new Date().toISOString(),
    grid: {
      extent: grid.extent,
      size: grid.size,
      spacing,
    },
    metrics: {
      boundaryCoherence: metrics.boundaryCoherence,
      finiteDifferenceQ: metrics.finiteDifferenceQ,
      maxNeighborAngle: metrics.maxNeighborAngle,
      qMax: metrics.qMax,
      qMin: metrics.qMin,
      solidAngleQ: metrics.solidAngleQ,
    },
    model: {
      boundary: meta.boundary,
      chargeClass: meta.chargeClass,
      expectedCharge: meta.expectedCharge,
      id: kind,
      name: meta.name,
      references: meta.references,
    },
    params,
    schemaVersion: 1,
  }
}

export function buildStateJson(
  kind: TextureId,
  meta: TextureMeta,
  params: TextureParams,
  grid: SpinGrid,
  metrics: TopologyMetrics,
  diagnostics: ResearchDiagnostics,
) {
  return JSON.stringify(buildExportPayload(kind, meta, params, grid, metrics, diagnostics), null, 2)
}

export function buildFieldCsv(grid: SpinGrid, metrics: TopologyMetrics) {
  const rows = ['i,j,x,y,nx,ny,nz,q_density']

  for (let j = 0; j < grid.size; j += 1) {
    for (let i = 0; i < grid.size; i += 1) {
      const spin = grid.spins[j * grid.size + i]
      const q = metrics.density[j * grid.size + i]
      const { x, y } = coordinates(grid, i, j)
      rows.push(
        [
          i,
          j,
          serializeNumber(x),
          serializeNumber(y),
          serializeNumber(spin.nx),
          serializeNumber(spin.ny),
          serializeNumber(spin.nz),
          serializeNumber(q),
        ].join(','),
      )
    }
  }

  return rows.join('\n')
}

export function downloadText(filename: string, mimeType: string, body: string) {
  const blob = new Blob([body], { type: mimeType })
  const url = URL.createObjectURL(blob)
  const link = document.createElement('a')
  link.href = url
  link.download = filename
  link.click()
  window.setTimeout(() => URL.revokeObjectURL(url), 0)
}

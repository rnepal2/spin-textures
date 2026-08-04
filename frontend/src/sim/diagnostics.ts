import type { Spin, SpinGrid, TextureId, TextureParams, TopologyMetrics } from '../types'
import { generateTexture } from './textures'
import { computeTopology } from './topology'
import { mul, sub } from './vector'

export type ConvergenceRow = {
  size: number
  q: number
  finiteDifferenceQ: number
  qMismatch: number
  maxNeighborDeg: number
  wallPoints: number
}

export type SweepPoint = {
  label: string
  value: number
  q: number
  deltaQ: number
  boundaryCoherence: number
  maxNeighborDeg: number
  stable: boolean
}

export type ResearchDiagnostics = {
  energy: EnergyProxy
  referenceQ: number
  convergence: ConvergenceRow[]
  ellipticitySweep: SweepPoint[]
  noiseSweep: SweepPoint[]
  stableEllipticityCount: number
  stableNoiseCount: number
}

export type EnergyProxy = {
  area: number
  bulkDmi: number
  exchange: number
  interfacialDmi: number
  perpendicularAnisotropy: number
  preferredDmi: 'bulk-like' | 'interfacial-like' | 'weak chirality'
}

function at(grid: SpinGrid, i: number, j: number): Spin {
  return grid.spins[j * grid.size + i]
}

function wallPoints(size: number, extent: number, params: TextureParams) {
  const spacing = (2 * extent) / (size - 1)
  return (2 * params.wallWidth) / spacing
}

function rowFromMetrics(size: number, extent: number, metrics: TopologyMetrics, params: TextureParams) {
  return {
    size,
    q: metrics.solidAngleQ,
    finiteDifferenceQ: metrics.finiteDifferenceQ,
    qMismatch: Math.abs(metrics.solidAngleQ - metrics.finiteDifferenceQ),
    maxNeighborDeg: (metrics.maxNeighborAngle * 180) / Math.PI,
    wallPoints: wallPoints(size, extent, params),
  }
}

function sweepPoint(
  kind: TextureId,
  params: TextureParams,
  referenceQ: number,
  label: string,
  value: number,
  overrides: Partial<TextureParams>,
): SweepPoint {
  const grid = generateTexture(kind, { ...params, ...overrides }, 61)
  const metrics = computeTopology(grid)
  const deltaQ = Math.abs(metrics.solidAngleQ - referenceQ)
  const maxNeighborDeg = (metrics.maxNeighborAngle * 180) / Math.PI

  return {
    label,
    value,
    q: metrics.solidAngleQ,
    deltaQ,
    boundaryCoherence: metrics.boundaryCoherence,
    maxNeighborDeg,
    stable: deltaQ < 0.08 && metrics.boundaryCoherence > 0.78 && maxNeighborDeg < 66,
  }
}

function derivativePair(grid: SpinGrid, i: number, j: number, spacing: number) {
  const dx = mul(sub(at(grid, i + 1, j), at(grid, i - 1, j)), 1 / (2 * spacing))
  const dy = mul(sub(at(grid, i, j + 1), at(grid, i, j - 1)), 1 / (2 * spacing))
  return { dx, dy }
}

function computeEnergyProxy(grid: SpinGrid): EnergyProxy {
  const spacing = (2 * grid.extent) / (grid.size - 1)
  const cellArea = spacing * spacing
  let exchange = 0
  let perpendicularAnisotropy = 0
  let interfacialDmi = 0
  let bulkDmi = 0
  let area = 0

  for (let j = 1; j < grid.size - 1; j += 1) {
    for (let i = 1; i < grid.size - 1; i += 1) {
      const spin = at(grid, i, j)
      const { dx, dy } = derivativePair(grid, i, j, spacing)
      const exchangeDensity =
        dx.nx * dx.nx +
        dx.ny * dx.ny +
        dx.nz * dx.nz +
        dy.nx * dy.nx +
        dy.ny * dy.ny +
        dy.nz * dy.nz
      const anisotropyDensity = 1 - spin.nz * spin.nz
      const interfacialDensity =
        spin.nz * (dx.nx + dy.ny) - (spin.nx * dx.nz + spin.ny * dy.nz)
      const bulkDensity = spin.nx * dy.nz - spin.ny * dx.nz + spin.nz * (dx.ny - dy.nx)

      exchange += exchangeDensity * cellArea
      perpendicularAnisotropy += anisotropyDensity * cellArea
      interfacialDmi += interfacialDensity * cellArea
      bulkDmi += bulkDensity * cellArea
      area += cellArea
    }
  }

  const normalizedExchange = exchange / Math.max(area, 1e-9)
  const normalizedAnisotropy = perpendicularAnisotropy / Math.max(area, 1e-9)
  const normalizedInterfacial = interfacialDmi / Math.max(area, 1e-9)
  const normalizedBulk = bulkDmi / Math.max(area, 1e-9)
  const preferredDmi =
    Math.max(Math.abs(normalizedBulk), Math.abs(normalizedInterfacial)) < 0.05
      ? 'weak chirality'
      : Math.abs(normalizedBulk) > Math.abs(normalizedInterfacial)
        ? 'bulk-like'
        : 'interfacial-like'

  return {
    area,
    bulkDmi: normalizedBulk,
    exchange: normalizedExchange,
    interfacialDmi: normalizedInterfacial,
    perpendicularAnisotropy: normalizedAnisotropy,
    preferredDmi,
  }
}

export function computeResearchDiagnostics(
  kind: TextureId,
  grid: SpinGrid,
  params: TextureParams,
  metrics: TopologyMetrics,
): ResearchDiagnostics {
  const referenceQ = metrics.solidAngleQ
  const convergence = [35, 51, 67, 83].map((size) => {
    const grid = generateTexture(kind, params, size)
    return rowFromMetrics(size, grid.extent, computeTopology(grid), params)
  })

  const ellipticitySweep = [0.58, 0.74, 0.9, 1.06, 1.22, 1.38, 1.54, 1.7].map((value) =>
    sweepPoint(kind, params, referenceQ, value.toFixed(2), value, { ellipticity: value }),
  )

  const noiseSweep = [0, 0.04, 0.08, 0.12, 0.16, 0.2, 0.24, 0.28, 0.32, 0.36].map((value) =>
    sweepPoint(kind, params, referenceQ, value.toFixed(2), value, { noise: value }),
  )

  return {
    energy: computeEnergyProxy(grid),
    referenceQ,
    convergence,
    ellipticitySweep,
    noiseSweep,
    stableEllipticityCount: ellipticitySweep.filter((point) => point.stable).length,
    stableNoiseCount: noiseSweep.filter((point) => point.stable).length,
  }
}

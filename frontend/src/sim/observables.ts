import type { SpinGrid, TextureId, TextureParams, TopologyMetrics } from '../types'

function wrapAngle(value: number) {
  const twoPi = Math.PI * 2
  return ((value % twoPi) + twoPi) % twoPi
}

function near(value: number, target: number, tolerance = 0.22) {
  const twoPi = Math.PI * 2
  const delta = Math.abs(wrapAngle(value - target))
  return Math.min(delta, twoPi - delta) < tolerance
}

function classifyHelicity(helicity: number) {
  if (near(helicity, 0)) return 'Néel-like, outward radial'
  if (near(helicity, Math.PI)) return 'Néel-like, inward radial'
  if (near(helicity, Math.PI / 2)) return 'Bloch-like, counterclockwise'
  if (near(helicity, (3 * Math.PI) / 2)) return 'Bloch-like, clockwise'
  return 'mixed helicity'
}

function dmiCompatibility(kind: TextureId, helicity: number) {
  if (kind === 'antiskyrmion') return 'anisotropic DMI class'
  if (kind === 'bimeron' || kind === 'meron') return 'in-plane background model'
  if (near(helicity, 0) || near(helicity, Math.PI)) return 'interfacial DMI analogue'
  if (near(helicity, Math.PI / 2) || near(helicity, (3 * Math.PI) / 2)) {
    return 'bulk chiral DMI analogue'
  }
  return 'interpolating helicity'
}

export function computeResearchObservables(
  kind: TextureId,
  grid: SpinGrid,
  metrics: TopologyMetrics,
  params: TextureParams,
) {
  const spacing = (2 * grid.extent) / (grid.size - 1)
  const meanMz = grid.spins.reduce((sum, spin) => sum + spin.nz, 0) / grid.spins.length
  const qMismatch = Math.abs(metrics.solidAngleQ - metrics.finiteDifferenceQ)
  const maxNeighborDeg = (metrics.maxNeighborAngle * 180) / Math.PI
  const wallPoints = (2 * params.wallWidth) / spacing
  const coreDiameterPoints = (2 * params.radius) / spacing
  const gyrovectorZ = -4 * Math.PI * metrics.solidAngleQ

  return {
    meanMz,
    emergentFluxQuanta: metrics.solidAngleQ,
    gyrovectorZ,
    topologicalHallProxy: Math.sign(metrics.solidAngleQ) === 0 ? 'vanishing' : metrics.solidAngleQ > 0 ? 'positive' : 'negative',
    qMismatch,
    maxNeighborDeg,
    spacing,
    wallPoints,
    coreDiameterPoints,
    helicityClass: classifyHelicity(params.helicity),
    dmiCompatibility: dmiCompatibility(kind, params.helicity),
    resolutionStatus:
      wallPoints >= 8 && maxNeighborDeg < 35
        ? 'well resolved'
        : wallPoints >= 5 && maxNeighborDeg < 55
          ? 'adequate'
          : 'under-resolved',
  }
}

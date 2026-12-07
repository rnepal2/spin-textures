import type { ReferenceId } from './data/references'

export type TextureId =
  | 'skyrmion'
  | 'antiskyrmion'
  | 'meron'
  | 'bimeron'
  | 'skyrmionium'
  | 'domain-wall'
  | 'vortex'

export type Spin = {
  nx: number
  ny: number
  nz: number
}

export type TextureParams = {
  radius: number
  wallWidth: number
  helicity: number
  polarity: 1 | -1
  vorticity: number
  ellipticity: number
  displacementX: number
  displacementY: number
  noise: number
  backgroundTilt: number
}

export type SpinGrid = {
  size: number
  extent: number
  spins: Spin[]
}

export type TopologyMetrics = {
  density: number[]
  finiteDifferenceQ: number
  solidAngleQ: number
  qMin: number
  qMax: number
  boundaryCoherence: number
  maxNeighborAngle: number
}

export type TextureMeta = {
  id: TextureId
  name: string
  shortName: string
  expectedCharge: string
  chargeClass: string
  boundary: string
  summary: string
  explanation: string
  references: ReferenceId[]
  parameters: Partial<TextureParams>
}

export type Route =
  | { name: 'explore'; id: TextureId }
  | { name: 'compare' }
  | { name: 'methodology' }
  | { name: 'research' }

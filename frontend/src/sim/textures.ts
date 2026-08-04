import type { Spin, SpinGrid, TextureId, TextureParams } from '../types'
import { normalize, rotateY, rotateZ, smoothstep } from './vector'

const DEFAULT_PARAMS: TextureParams = {
  radius: 0.48,
  wallWidth: 0.3,
  helicity: 0,
  polarity: 1,
  vorticity: 1,
  ellipticity: 1,
  displacementX: 0,
  displacementY: 0,
  noise: 0,
  backgroundTilt: 0,
}

function deterministicNoise(x: number, y: number, channel: number) {
  const seed = Math.sin(x * 127.1 + y * 311.7 + channel * 74.7) * 43758.5453123
  return 2 * (seed - Math.floor(seed)) - 1
}

function applyPerturbations(spin: Spin, x: number, y: number, params: TextureParams): Spin {
  let perturbed = spin
  if (params.noise > 0) {
    const amp = params.noise
    perturbed = {
      nx: spin.nx + amp * deterministicNoise(x, y, 0),
      ny: spin.ny + amp * deterministicNoise(x, y, 1),
      nz: spin.nz + amp * deterministicNoise(x, y, 2),
    }
  }
  if (params.backgroundTilt !== 0) {
    perturbed = rotateY(perturbed, params.backgroundTilt)
  }
  return normalize(perturbed)
}

function localCoordinates(x: number, y: number, params: TextureParams) {
  const ellipticity = Math.max(0.2, params.ellipticity)
  const lx = (x - params.displacementX) / ellipticity
  const ly = (y - params.displacementY) * ellipticity
  return {
    lx,
    ly,
    r: Math.hypot(lx, ly),
    phi: Math.atan2(ly, lx),
  }
}

function radialWallTheta(r: number, params: TextureParams) {
  const wall = Math.max(0.025, params.wallWidth)
  const edge0 = Math.max(0, params.radius - wall)
  const edge1 = params.radius + wall
  return Math.PI * smoothstep(edge0, edge1, r)
}

function skyrmionBase(x: number, y: number, params: TextureParams, anti = false): Spin {
  const { r, phi } = localCoordinates(x, y, params)
  const theta = radialWallTheta(r, params)
  const winding = anti ? -params.vorticity : params.vorticity
  const azimuth = winding * phi + params.helicity
  return applyPerturbations(
    {
      nx: Math.sin(theta) * Math.cos(azimuth),
      ny: Math.sin(theta) * Math.sin(azimuth),
      nz: params.polarity * Math.cos(theta),
    },
    x,
    y,
    params,
  )
}

function sampleMeron(x: number, y: number, params: TextureParams): Spin {
  const { r, phi } = localCoordinates(x, y, params)
  const wall = Math.max(0.025, params.wallWidth)
  const transition = smoothstep(Math.max(0, params.radius - wall), params.radius + wall, r)
  const theta = 0.5 * Math.PI * transition
  const azimuth = params.vorticity * phi + params.helicity
  return applyPerturbations(
    {
      nx: Math.sin(theta) * Math.cos(azimuth),
      ny: Math.sin(theta) * Math.sin(azimuth),
      nz: params.polarity * Math.cos(theta),
    },
    x,
    y,
    params,
  )
}

function sampleBimeron(x: number, y: number, params: TextureParams): Spin {
  const spin = rotateZ(rotateY(skyrmionBase(x, y, params), Math.PI / 2), params.helicity * 0.35)
  return applyPerturbations(spin, x, y, params)
}

function sampleSkyrmionium(x: number, y: number, params: TextureParams): Spin {
  const { r, phi } = localCoordinates(x, y, params)
  const outer = params.radius + Math.max(0.04, params.wallWidth) * 1.85
  const theta = 2 * Math.PI * smoothstep(0, outer, r)
  const azimuth = params.vorticity * phi + params.helicity
  return applyPerturbations(
    {
      nx: Math.sin(theta) * Math.cos(azimuth),
      ny: Math.sin(theta) * Math.sin(azimuth),
      nz: params.polarity * Math.cos(theta),
    },
    x,
    y,
    params,
  )
}

function sampleDomainWall(x: number, y: number, params: TextureParams): Spin {
  const { lx } = localCoordinates(x, y, params)
  const nz = params.polarity * Math.tanh(lx / Math.max(0.025, params.wallWidth))
  const transverse = Math.sqrt(Math.max(0, 1 - nz * nz))
  return applyPerturbations(
    {
      nx: transverse * Math.cos(params.helicity),
      ny: transverse * Math.sin(params.helicity),
      nz,
    },
    x,
    y,
    params,
  )
}

function sampleVortex(x: number, y: number, params: TextureParams): Spin {
  const { r, phi } = localCoordinates(x, y, params)
  const core = Math.exp(-Math.pow(r / Math.max(0.05, params.radius * 0.42), 2))
  const nz = params.polarity * core
  const transverse = Math.sqrt(Math.max(0, 1 - nz * nz))
  const azimuth = params.vorticity * phi + params.helicity + Math.PI / 2
  return applyPerturbations(
    { nx: transverse * Math.cos(azimuth), ny: transverse * Math.sin(azimuth), nz },
    x,
    y,
    params,
  )
}

function sampleSpin(kind: TextureId, x: number, y: number, params: TextureParams): Spin {
  switch (kind) {
    case 'skyrmion':
      return skyrmionBase(x, y, params)
    case 'antiskyrmion':
      return skyrmionBase(x, y, params, true)
    case 'meron':
      return sampleMeron(x, y, params)
    case 'bimeron':
      return sampleBimeron(x, y, params)
    case 'skyrmionium':
      return sampleSkyrmionium(x, y, params)
    case 'domain-wall':
      return sampleDomainWall(x, y, params)
    case 'vortex':
      return sampleVortex(x, y, params)
  }
}

export function generateTexture(
  kind: TextureId,
  params: TextureParams,
  size = 100,
  extent = 1.35,
): SpinGrid {
  const spins: Spin[] = []
  const step = (2 * extent) / (size - 1)
  for (let j = 0; j < size; j += 1) {
    const y = -extent + j * step
    for (let i = 0; i < size; i += 1) {
      const x = -extent + i * step
      spins.push(sampleSpin(kind, x, y, params))
    }
  }
  return { size, extent, spins }
}

export function mergeParams(overrides: Partial<TextureParams> = {}): TextureParams {
  return { ...DEFAULT_PARAMS, ...overrides }
}

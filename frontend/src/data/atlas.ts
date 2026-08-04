import type { TextureId, TextureMeta } from '../types'

export const ATLAS: TextureMeta[] = [
  {
    id: 'skyrmion',
    name: 'Skyrmion',
    shortName: 'Skyrmion',
    expectedCharge: 'Q = pv',
    chargeClass: 'integer winding',
    boundary: 'uniform out-of-plane background',
    summary: 'A compact two-dimensional winding whose boundary compactifies the plane into one spin-sphere covering.',
    explanation:
      'The radial profile flips the core relative to a uniform background. Helicity rotates the in-plane arrows without changing the topological class.',
    references: ['gungordu2016', 'kovalev2018', 'nepal2019', 'berg1981'],
    parameters: { radius: 0.48, wallWidth: 0.3, helicity: Math.PI / 4 },
  },
  {
    id: 'antiskyrmion',
    name: 'Antiskyrmion',
    shortName: 'Anti',
    expectedCharge: 'Q = −pv',
    chargeClass: 'opposite winding',
    boundary: 'uniform out-of-plane background',
    summary: 'A symmetry-distinct winding with alternating wall character and the opposite charge sign convention.',
    explanation:
      'The antiskyrmion reverses the azimuthal winding. The density map makes the sign flip more obvious than the texture alone.',
    references: ['kovalev2018', 'raeliarijaona2018', 'sandhoefner2021', 'nayak2017'],
    parameters: { radius: 0.48, wallWidth: 0.3, helicity: 0 },
  },
  {
    id: 'meron',
    name: 'Meron',
    shortName: 'Meron',
    expectedCharge: 'Q ≈ pv/2',
    chargeClass: 'half winding',
    boundary: 'in-plane asymptotic boundary',
    summary: 'A half-skyrmion texture whose far field approaches the equator rather than a pole.',
    explanation:
      'The far field approaches the equator instead of a single pole. This is why the charge is half-like and boundary-sensitive.',
    references: ['nagaosa2013', 'gao2020', 'berg1981'],
    parameters: { radius: 0.52, wallWidth: 0.3, helicity: Math.PI / 2 },
  },
  {
    id: 'bimeron',
    name: 'Bimeron',
    shortName: 'Bimeron',
    expectedCharge: 'Q = pv',
    chargeClass: 'paired half winding',
    boundary: 'mostly in-plane background',
    summary: 'A skyrmion-equivalent winding expressed on an in-plane magnetic background.',
    explanation:
      'The atlas uses a rotated skyrmion ansatz as a compact analytic bimeron model, preserving the unit charge while changing the visual boundary texture.',
    references: ['sandhoefner2021', 'gao2020', 'berg1981'],
    parameters: { radius: 0.5, wallWidth: 0.3, helicity: Math.PI / 3 },
  },
  {
    id: 'skyrmionium',
    name: 'Skyrmionium',
    shortName: '2π',
    expectedCharge: 'Q ≈ 0',
    chargeClass: 'compensated winding',
    boundary: 'same pole at center and boundary',
    summary: 'A target-like 2π texture whose positive and negative topological-density rings compensate.',
    explanation:
      'The texture contains strong local curvature, but the total winding vanishes because the map returns to the same pole.',
    references: ['zhang2018', 'nagaosa2013', 'berg1981'],
    parameters: { radius: 0.42, wallWidth: 0.3, helicity: Math.PI / 4 },
  },
  {
    id: 'domain-wall',
    name: 'Domain Wall',
    shortName: 'Wall',
    expectedCharge: 'Q ≈ 0',
    chargeClass: '1D transition',
    boundary: 'opposite domains',
    summary: 'A stripe-like transition between two magnetic domains.',
    explanation:
      'A domain wall is not a closed 2D skyrmion map in this simple setting, so it is useful as a boundary-condition contrast object.',
    references: ['raeliarijaona2018', 'rohart2013', 'berg1981'],
    parameters: { radius: 0.48, wallWidth: 0.3, helicity: 0 },
  },
  {
    id: 'vortex',
    name: 'Vortex',
    shortName: 'Vortex',
    expectedCharge: 'boundary-sensitive',
    chargeClass: 'circulation',
    boundary: 'circulating in-plane edge',
    summary: 'A swirling in-plane texture with an out-of-plane core.',
    explanation:
      'The vortex illustrates why visible winding and skyrmion charge are related but not identical. The boundary is not a single fixed spin.',
    references: ['nagaosa2013', 'berg1981'],
    parameters: { radius: 0.45, wallWidth: 0.3, helicity: 0 },
  },
]

export const ATLAS_BY_ID = Object.fromEntries(ATLAS.map((item) => [item.id, item])) as Record<
  TextureId,
  TextureMeta
>

export function isTextureId(value: string): value is TextureId {
  return Object.prototype.hasOwnProperty.call(ATLAS_BY_ID, value)
}

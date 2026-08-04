const RESEARCH_REFERENCES = {
  gungordu2016: {
    title: 'Stability of skyrmion lattices and symmetries of quasi-two-dimensional chiral magnets',
    authors: 'Güngördü, Nepal, Tretiakov, Belashchenko & Kovalev',
    venue: 'Physical Review B, 2016',
    href: 'https://doi.org/10.1103/PhysRevB.93.064428',
    note: 'General quasi-2D DMI tensor, symmetry-dependent helicity, and skyrmion/antiskyrmion stability.',
  },
  raeliarijaona2018: {
    title: 'Boundary twists, instabilities, and creation of skyrmions and antiskyrmions',
    authors: 'Raeliarijaona, Nepal & Kovalev',
    venue: 'Physical Review Materials, 2018',
    href: 'https://doi.org/10.1103/PhysRevMaterials.2.124401',
    note: 'General DMI boundary conditions and Néel, Bloch, or intermediate interface twists.',
  },
  sandhoefner2021: {
    title: 'Regular and in-plane skyrmions and antiskyrmions from boundary instabilities',
    authors: 'Sandhoefner, Raeliarijaona, Nepal, Snyder-Tinoco & Kovalev',
    venue: 'Physical Review B, 2021',
    href: 'https://doi.org/10.1103/PhysRevB.104.064417',
    note: 'Regular and in-plane textures (bimerons), DMI interfaces, and boundary-instability generation.',
  },
  kovalev2018: {
    title: 'Skyrmions and Antiskyrmions in Quasi-Two-Dimensional Magnets',
    authors: 'Kovalev & Sandhoefner',
    venue: 'Frontiers in Physics, 2018',
    href: 'https://doi.org/10.3389/fphy.2018.00098',
    note: 'Primary convention source: core polarity p, Q=p for skyrmions, and Q=−p for antiskyrmions at unit vorticity.',
  },
  nepal2019: {
    title: 'Stability, Dynamics, and Nucleation of Magnetic Skyrmions',
    authors: 'Rabindra Nepal',
    venue: 'University of Nebraska–Lincoln dissertation, 2019',
    href: 'https://digitalcommons.unl.edu/dissertations/AAI22588295/',
    note: 'Project-network synthesis of DMI symmetry, helicity, stability, dynamics, and boundary nucleation.',
  },
  criado2022: {
    title: 'Simulating anti-skyrmions on a lattice',
    authors: 'Criado, Schenk, Spannowsky, Hatton & Turnbull',
    venue: 'Scientific Reports, 2022',
    href: 'https://www.nature.com/articles/s41598-022-22043-0',
    note: 'Dense spin-lattice visual convention and lattice-model context for Bloch, Néel and antiskyrmion textures.',
  },
  nagaosa2013: {
    title: 'Topological properties and dynamics of magnetic skyrmions',
    authors: 'Nagaosa & Tokura',
    venue: 'Nature Nanotechnology, 2013',
    href: 'https://www.nature.com/articles/nnano.2013.243',
    note: 'Review background for skyrmion topology, emergent fields, and winding-number interpretation.',
  },
  koshibae2016: {
    title: 'Theory of antiskyrmions in magnets',
    authors: 'Koshibae & Nagaosa',
    venue: 'Nature Communications, 2016',
    href: 'https://www.nature.com/articles/ncomms10542',
    note: 'Continuum sign conventions for vorticity, helicity, boundary condition, and antiskyrmion number.',
  },
  nayak2017: {
    title: 'Magnetic antiskyrmions above room temperature in tetragonal Heusler materials',
    authors: 'Nayak et al.',
    venue: 'Nature, 2017',
    href: 'https://www.nature.com/articles/nature23466',
    note: 'Experimental antiskyrmion context and alternating Bloch/Néel wall character.',
  },
  gao2020: {
    title: 'Bimeron clusters in chiral antiferromagnets',
    authors: 'Gao et al.',
    venue: 'npj Computational Materials, 2020',
    href: 'https://www.nature.com/articles/s41524-020-00435-y',
    note: 'Bimeron topological-number definition and in-plane-background interpretation.',
  },
  zhang2018: {
    title: 'Skyrmionium: high velocity without the skyrmion Hall effect',
    authors: 'Zhang et al.',
    venue: 'Scientific Reports, 2018',
    href: 'https://www.nature.com/articles/s41598-018-34934-2',
    note: 'Skyrmionium as a zero-total-charge texture with compensating radial structure.',
  },
  neubauer2009: {
    title: 'Topological Hall effect in the A phase of MnSi',
    authors: 'Neubauer et al.',
    venue: 'Physical Review Letters, 2009',
    href: 'https://doi.org/10.1103/PhysRevLett.102.186602',
    note: 'Connection between real-space Berry curvature and topological Hall measurements in skyrmion phases.',
  },
  berg1981: {
    title: 'Definition and statistical distributions of a topological number in the lattice O(3) model',
    authors: 'Berg & Lüscher',
    venue: 'Nuclear Physics B, 1981',
    href: 'https://doi.org/10.1016/0550-3213(81)90568-X',
    note: 'Solid-angle lattice definition used as the robust discrete estimator for total topological charge.',
  },
  bogdanov1994: {
    title: 'Thermodynamically stable magnetic vortex states in magnetic crystals',
    authors: 'Bogdanov & Hubert',
    venue: 'Journal of Magnetism and Magnetic Materials, 1994',
    href: 'https://doi.org/10.1016/0304-8853(94)90046-9',
    note: 'Micromagnetic context for exchange, anisotropy and Dzyaloshinskii-Moriya terms that stabilize chiral spin textures.',
  },
  rohart2013: {
    title: 'Skyrmion confinement in ultrathin film nanostructures in the presence of Dzyaloshinskii-Moriya interaction',
    authors: 'Rohart & Thiaville',
    venue: 'Physical Review B, 2013',
    href: 'https://doi.org/10.1103/PhysRevB.88.184422',
    note: 'Reference for interfacial-DMI skyrmion energetics and boundary effects in ultrathin magnetic films.',
  },
  thyng2016: {
    title: 'Beautiful colormaps for oceanography: cmocean',
    authors: 'Thyng et al.',
    venue: 'Oceanography, 2016',
    href: 'https://matplotlib.org/cmocean/index.html',
    note: 'Guidance for perceptually uniform sequential, diverging, and cyclic scientific color choices.',
  },
} as const

export type ReferenceId = keyof typeof RESEARCH_REFERENCES

export const METHODOLOGY_REFERENCE_IDS: ReferenceId[] = [
  'gungordu2016',
  'raeliarijaona2018',
  'sandhoefner2021',
  'kovalev2018',
  'nepal2019',
  'criado2022',
  'nagaosa2013',
  'koshibae2016',
  'nayak2017',
  'gao2020',
  'zhang2018',
  'neubauer2009',
  'berg1981',
  'bogdanov1994',
  'rohart2013',
  'thyng2016',
]

export function referencesFor(ids: ReferenceId[]) {
  return ids.map((id) => RESEARCH_REFERENCES[id])
}

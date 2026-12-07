"""Deterministic checks for the local-anisotropy experiment."""
import unittest

import numpy as np

from defect_gate import MAT, chart, coordinates, energy_gradient, neel_seed, normalize, patch, readout
from src.atomistic import TriangularLattice


class DefectChecks(unittest.TestCase):
    def setUp(self):
        self.n = 12
        self.center = (6+1/3, 6+1/3)
        self.lattice = TriangularLattice(self.n, self.n, True)
        self.spins = normalize(np.random.default_rng(71).normal(size=(self.n, self.n, 3)))
        self.uniform = np.zeros_like(self.spins)
        self.uniform[..., 2] = 1.
        self.k = patch(self.n, self.center, -.25, .85)

    def test_relative_energy_matches_reference(self):
        bulk = self.lattice.energy_gradient(self.spins, MAT, 4.)[0].total_mev
        reference = self.lattice.energy_gradient(self.uniform, MAT, 4.)[0].total_mev
        extra = np.sum(self.k*(1-self.spins[..., 2]**2))
        e = energy_gradient(self.lattice, self.spins, 4., self.k)[0]
        self.assertAlmostEqual(e, bulk-reference+extra, places=10)
        self.assertEqual(energy_gradient(self.lattice, self.uniform, 4., self.k)[0], 0.)

    def test_patch_gradient(self):
        v = np.random.default_rng(18).normal(size=self.spins.shape)
        s = self.spins
        v -= np.sum(v*s, axis=-1, keepdims=True)*s
        eps = 4e-6
        e_plus, e_minus = [energy_gradient(self.lattice, normalize(s+a*eps*v), 4., self.k)[0]
                           for a in (1, -1)]
        _, g = energy_gradient(self.lattice, s, 4., self.k)
        self.assertAlmostEqual((e_plus-e_minus)/(2*eps), np.sum(v*g), places=6)

    def test_chart(self):
        s = self.spins
        ex = normalize(np.cross(s, np.eye(3)[np.argmin(np.abs(s), axis=-1)]))
        axes = np.stack((ex, np.cross(s, ex)), axis=-1)
        coords = np.random.default_rng(911).normal(size=(*s.shape[:-1], 2))
        a, d = chart(coords, s, axes)
        np.testing.assert_allclose(np.linalg.norm(a, axis=-1), 1.)
        eps = 2e-6
        v = np.flip(coords, axis=-1)
        calc = (chart(coords+eps*v, s, axes)[0] - chart(coords-eps*v, s, axes)[0])/(2*eps)
        theory = 2/d*(np.einsum('...kj,...j->...k', axes, v) -
                      np.sum(coords*v, axis=-1, keepdims=True)*(a+s))
        np.testing.assert_allclose(calc, theory, atol=2e-10)

    def test_coordinates_and_readout_wrap(self):
        x, y = coordinates(self.n, self.center)
        x_shift, y_shift = coordinates(self.n, (self.center[0]+self.n, self.center[1]))
        np.testing.assert_allclose(np.hypot(x, y), np.hypot(x_shift, y_shift))
        seed = neel_seed(48, (24+1/3, 24+1/3))
        L = TriangularLattice(48, 48, True)
        shifted = np.roll(seed, 23, axis=1)
        info = readout(L, shifted, 0., 0., 0, 4., (24+1/3, 24+1/3))
        self.assertAlmostEqual(info['Q'], -1, places=8)
        self.assertAlmostEqual(info['core_offset_nm'], 23*MAT.spacing_nm, places=2)


if __name__ == '__main__':
    unittest.main()

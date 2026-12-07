"""Numerical checks independent of the stored continuation cases."""
import unittest

import numpy as np

from barrier_gate import unit
from field_gate import MAT, tangent_hessian
from saddle_sweep import energy_force, mirror_projections, stationary
from src.atomistic import TriangularLattice


class SaddleSweepTests(unittest.TestCase):
    def setUp(self):
        self.L = TriangularLattice(9, 7, (True, False))
        self.rng = np.random.default_rng(35490)
        self.a = unit(self.rng.normal(size=(7, 9, 3)))

    def test_reflections_are_involutions_and_preserve_energy(self):
        for mirror in mirror_projections(self.a):
            np.testing.assert_array_equal(mirror(mirror(self.a)), self.a)
            self.assertAlmostEqual(energy_force(self.L, mirror(self.a), 4.7)[0],
                                   energy_force(self.L, self.a, 4.7)[0], places=10)

    def test_constrained_hessian_curvature_off_stationary(self):
        a = self.a
        H, u, _ = tangent_hessian(self.L, a, 5.)
        v = self.rng.normal(size=H.shape[0])
        v /= np.linalg.norm(v)
        tangent_direction = np.einsum('nia,na->ni', u, v.reshape(-1, 2)).reshape(a.shape)
        d = 1e-3
        E = lambda s: self.L.energy_gradient(s, MAT, 5.)[0].total_mev
        dd = (E(unit(a + d*tangent_direction)) + E(unit(a - d*tangent_direction)) - 2*E(a))/d**2
        self.assertLess(abs(dd - v @ (H @ v)), 3e-5)

    def test_nonminimum_stationary_fixture(self):
        # Uniform -z is stationary for a periodic film despite sufficiently
        # positive field making it unstable. The root solver must not minimize H.
        L = TriangularLattice(9, 7, True)
        a = np.zeros((7, 9, 3))
        a[..., 2] = -1
        a[..., 0] = .01
        b = stationary(L, unit(a), 7.)
        np.testing.assert_allclose(b[..., 2], -1., atol=1e-10)


if __name__ == '__main__':
    unittest.main()

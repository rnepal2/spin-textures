"""Checks that require the optional research dependency."""

import unittest

try:
    import numpy as np
except ModuleNotFoundError as error:
    if error.name != "numpy":
        raise
    raise unittest.SkipTest("Install the research extra to test atomistic physics.") from error

from src.atomistic import MU_B_MEV_PER_T, Material, TriangularLattice
from src.models import Spin
from src.topology import triangle_solid_angle


class AtomisticTests(unittest.TestCase):
    def test_uniform_state(self):
        spins = np.zeros((3, 4, 3))
        spins[..., 2] = 1
        material = Material()
        for periodic, bonds in [(False, 23), (True, 36), ((True, False), 28), ((False, True), 30)]:
            with self.subTest(periodic=periodic):
                lattice = TriangularLattice(4, 3, periodic)
                energy, gradient = lattice.energy_gradient(spins, material, 4)
                self.assertAlmostEqual(energy.exchange_mev, -bonds * material.exchange_mev)
                self.assertEqual(energy.dmi_mev, 0)
                self.assertAlmostEqual(energy.anisotropy_mev, -12 * material.anisotropy_mev)
                self.assertAlmostEqual(energy.zeeman_mev, -12 * 3 * MU_B_MEV_PER_T * 4)
                torque = np.cross(spins, gradient)
                if periodic is True:
                    np.testing.assert_allclose(torque, 0, atol=1e-12)
                else:
                    np.testing.assert_allclose(torque[1:-1, 1:-1], 0, atol=1e-12)
                    self.assertGreater(np.linalg.norm(torque), 0)
                self.assertEqual(lattice.charge(spins), 0)

    def test_dmi_sign_on_horizontal_bond(self):
        lattice = TriangularLattice(2, 2, False)
        spins = np.zeros((2, 2, 3))
        # Isolate one bond in the unconstrained Cartesian energy evaluator.
        spins[0, 0] = (0, 0, 1)
        spins[0, 1] = (1, 0, 0)
        material = Material(exchange_mev=0, dmi_mev=2, anisotropy_mev=0)
        energy, _ = lattice.energy_gradient(spins, material, 0)
        self.assertAlmostEqual(energy.dmi_mev, -2)

    def test_gradient_against_finite_differences(self):
        rng = np.random.default_rng(17)
        spins = rng.normal(size=(4, 5, 3))
        spins /= np.linalg.norm(spins, axis=-1, keepdims=True)
        delta = 1e-6
        material = Material()
        for periodic in (False, True, (True, False), (False, True)):
            lattice = TriangularLattice(5, 4, periodic)
            _, gradient = lattice.energy_gradient(spins, material, 3.4)
            for index in np.ndindex(spins.shape):
                offset = np.zeros_like(spins)
                offset[index] = delta
                high, _ = lattice.energy_gradient(spins + offset, material, 3.4)
                low, _ = lattice.energy_gradient(spins - offset, material, 3.4)
                self.assertAlmostEqual(
                    (high.total_mev - low.total_mev) / (2 * delta), gradient[index], places=7
                )

    def test_triangle_orientation_matches_atlas(self):
        a, b, c = (Spin(0, 0, 1), Spin(1, 0, 0), Spin(0, 1, 0))
        d = c
        spins = np.array([[(s.nx, s.ny, s.nz) for s in pair] for pair in [(a, b), (c, d)]])
        expected = (triangle_solid_angle(a, b, c) + triangle_solid_angle(b, d, c)) / (4 * np.pi)
        self.assertAlmostEqual(TriangularLattice(2, 2, False).charge(spins), expected)
        self.assertAlmostEqual(expected, 0.125)

    def test_skyrmion_charge_and_wrapped_translation(self):
        size = 41
        j, i = np.indices((size, size)) - size // 2
        x, y = i + j / 2, j * np.sqrt(3) / 2
        theta = np.pi * np.maximum(0, 1 - np.hypot(x, y) / 10)
        phi = np.arctan2(y, x)
        spins = np.stack((np.sin(theta) * np.cos(phi), np.sin(theta) * np.sin(phi),
                          np.cos(theta)), axis=-1)
        periodic = TriangularLattice(size, size, True)
        crossed_edge = np.roll(spins, (19, 19), axis=(0, 1))
        self.assertAlmostEqual(periodic.charge(spins), -1)
        self.assertAlmostEqual(periodic.charge(crossed_edge), -1)
        open_lattice = TriangularLattice(size, size, False)
        self.assertAlmostEqual(open_lattice.charge(spins), -1)
        self.assertGreater(open_lattice.charge(crossed_edge), -0.9)

    def test_periodic_strip_seam_has_no_charge_loss(self):
        n = 41
        j, i = np.indices((n, n)) - n//2
        theta = np.pi * np.maximum(0, 1 - np.hypot(i + j/2, j*np.sqrt(3)/2)/10)
        phi = np.arctan2(j*np.sqrt(3)/2, i+j/2)
        a = np.stack((np.sin(theta)*np.cos(phi), np.sin(theta)*np.sin(phi), np.cos(theta)), axis=-1)
        L = TriangularLattice(n, n, (True, False))
        self.assertEqual(len(L.triangles), 2*n*(n-1))
        self.assertAlmostEqual(L.charge(a), -1)
        self.assertAlmostEqual(L.charge(np.roll(a, 20, axis=1)), -1)
        shifted = np.zeros_like(a)
        shifted[..., 2] = 1
        shifted[20:] = a[:-20]
        self.assertGreater(L.charge(shifted), -.9)

import unittest

import numpy as np

from phase_orientation import rotation
from phase_reference import tensor
from phase_relaxation import Cell


class RotatedCellTests(unittest.TestCase):
    def test_pure_rashba_invariant_under_co_rotation(self):
        c = Cell(17,"SC","rashba")
        s = c.seed(-.55)
        e0 = c.evaluate(s,.6,1.3,gradient=False)[0]
        r = rotation(43)
        lab = np.eye(3)
        lab[:2,:2] = r
        c.dmi = tensor("rashba") @ r
        self.assertAlmostEqual(c.evaluate(s @ lab.T,.6,1.3,gradient=False)[0],e0,places=12)

    def test_rotating_axes_keeps_tensor_singular_values(self):
        t=tensor("mixed_5_to_1")
        np.testing.assert_allclose(np.linalg.svd(t @ rotation(39),compute_uv=False),
                                   np.linalg.svd(t,compute_uv=False),atol=1e-12)

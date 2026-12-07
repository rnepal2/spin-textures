"""Checks for the free affine-cell continuum candidate solver."""
import unittest
import numpy as np

from flight_phase_affine import AffineCell
from phase_relaxation import Cell, normalize
from phase_reference import tensor


class AffineTests(unittest.TestCase):
    def test_paper_mixed_tensor_signs_and_normalization(self):
        t = tensor("mixed_5_to_1")
        np.testing.assert_allclose(t*np.sqrt(26), [[0,4],[-6,0],[0,0]])
        self.assertAlmostEqual(np.linalg.norm(t)**2,2.)

    def test_affine_minimum_reduces_to_rectangular_formula_if_constrained(self):
        n=25
        s=Cell(n,"SC","mixed_5_to_1").seed(-.55)
        rect=Cell(n,"SC","mixed_5_to_1")
        affine=AffineCell(n,"SC","mixed_5_to_1")
        fixed=rect.evaluate(s,.6,1.3)
        free=affine.evaluate(s,.6,1.3)
        A,_,_,gram,M=free[2]
        B=np.diag([t["inverse_scale"] for t in fixed[2]])
        energy=lambda R:.5*np.trace(R@gram@R.T)+np.trace(R@M)+np.mean(.6*s[...,2]**2+1.3*s[...,2])
        self.assertAlmostEqual(fixed[0],energy(B),places=13)
        self.assertAlmostEqual(free[0],energy(A),places=13)
        self.assertLessEqual(free[0],fixed[0]+1e-14)
        for d in np.random.default_rng(5).normal(size=(4,2,2)):
            self.assertGreater(energy(A+.1*d),energy(A))

    def test_envelope_spin_gradient_finite_difference(self):
        c=AffineCell(19,"SC","mixed_5_to_1",orientation=25)
        rng=np.random.default_rng(139)
        z=normalize(c.seed(-.55)+.014*rng.normal(size=(19,19,3)))[0].ravel()
        d=rng.normal(size=z.shape)
        d/=np.linalg.norm(d)
        f,g=c.objective(z,.6,1.3)
        step=2e-5
        numeric=(c.objective(z+step*d,.6,1.3)[0]-c.objective(z-step*d,.6,1.3)[0])/(2*step)
        self.assertAlmostEqual(numeric,g@d,places=7)


if __name__=="__main__":
    unittest.main()

import unittest

import numpy as np

from phase_reference import TAU
from phase_relaxation import Cell, q_periodic, upsample


class ContinuumCellTests(unittest.TestCase):
    def test_normalized_objective_directional_gradient(self):
        rng = np.random.default_rng(50)
        for name in ("SkX","SC"):
            c = Cell(17,name)
            z = c.seed(-.75).ravel() + .01*rng.normal(size=3*17**2)
            _,g = c.objective(z,.8,.7)
            d = rng.normal(size=g.shape)
            d /= np.linalg.norm(d)
            eps = 1e-5
            fd = (c.objective(z+eps*d,.8,.7)[0]-c.objective(z-eps*d,.8,.7)[0])/(2*eps)
            self.assertAlmostEqual(g@d,fd,places=7)

    def test_variable_pitch_recovers_circular_spiral(self):
        n = 17
        c = Cell(n,"SC")
        cos = np.cos(TAU*np.arange(n)/n)
        sin = np.sin(TAU*np.arange(n)/n)
        spin = np.broadcast_to(np.stack((sin,np.zeros(n),cos),axis=-1),(n,n,3)).copy()
        e,g,terms = c.evaluate(spin,0.,0.)
        self.assertAlmostEqual(e,-.5,places=13)
        self.assertAlmostEqual(terms[0]["inverse_scale"],1.,places=13)
        self.assertAlmostEqual(terms[0]["virial"],0.,places=13)
        tangent = g-(g*spin).sum(axis=-1,keepdims=True)*spin
        self.assertLess(np.max(np.linalg.norm(tangent,axis=-1)),1e-12)
        self.assertAlmostEqual(q_periodic(spin),0.)

    def test_rectangular_seeds_capacity(self):
        for name,q in (("SkX",2),("SC",1)):
            s = Cell(33,name).seed(-.75)
            self.assertAlmostEqual(q_periodic(s),q,places=10)
            self.assertAlmostEqual(q_periodic(upsample(s,49)),q,places=10)

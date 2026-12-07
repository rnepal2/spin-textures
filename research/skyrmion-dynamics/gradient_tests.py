import tempfile
from pathlib import Path
import unittest
import numpy as np

import gradient_gate as g
import thermal_gate as t
from src.atomistic import TriangularLattice


class GradientTests(unittest.TestCase):
    def test_periodic_baths_mirror_with_matched_mean(self):
        n=36
        plus=g.profile(n,13.25,25,12)
        minus=g.profile(n,13.25,25,-12)
        np.testing.assert_allclose((plus+minus)/2,25)
        self.assertAlmostEqual(float(plus.mean()),25)
        self.assertGreaterEqual(float(plus.min()),13)
        self.assertLessEqual(float(plus.max()),37)

    def test_periodic_trace_unwraps_oblique_coordinates(self):
        n=36
        a=t.seed(n,1/3)
        frames=np.array([np.roll(a,shift=(i,i),axis=(0,1)) for i in range(n+2)])
        got=g.track(frames,TriangularLattice(n,n,True),1.)['trace'][-1]['xy_nm']
        np.testing.assert_allclose(got,(n+1)*g.MAT.spacing_nm*np.array([1.5,np.sqrt(3)/2]),atol=1e-9)

    def test_constant_bath_is_identical_to_thermal_engine(self):
        n=7
        rng=np.random.default_rng(87252)
        a=rng.normal(size=(n,n,3))
        a/=np.linalg.norm(a,axis=-1,keepdims=True)
        with tempfile.TemporaryDirectory() as d:
            base,gradient=(Path(d)/x for x in ('base','gradient'))
            t.build(base)
            g.build(gradient)
            for dt in (.001,.002):
                result=g.evolve(gradient,a,np.full((n,n),25.),dt,.02,.01,3554,4.)
                expected=t.evolve(base,a,field=4.,temperature=25.,dt=dt,horizon=.02,cadence=.01,
                                  rng_seed=3554,noise_substeps=round(dt/.001))
                np.testing.assert_array_equal(result,expected)

    def test_loss_does_not_receive_final_fake_center(self):
        n=36
        a=t.seed(n,1/3)
        z=np.zeros_like(a); z[...,2]=1
        r=g.track(np.array([a,a,z,z,z]),TriangularLattice(n,n,True),1.)
        self.assertTrue(r['observed'])
        self.assertIsNone(r['trace'][-1]['xy_nm'])


if __name__=='__main__':
    unittest.main()

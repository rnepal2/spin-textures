"""Independent tests for the seeded Stratonovich integrator and survival summary."""
import json
import tempfile
from pathlib import Path
import unittest

import numpy as np
from scipy.stats import kstest

from field_gate import MAT
from src.atomistic import Material, MU_B_MEV_PER_T, TriangularLattice
from thermal_gate import KB, build, evolve, loss, survival, endpoint_interval


FREE = Material(exchange_mev=0,dmi_mev=0,anisotropy_mev=0)
GAMMA = .176086


class ThermalTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.TemporaryDirectory(prefix="thermal-tests-")
        cls.addClassCleanup(cls.tmp.cleanup)
        cls.engine = Path(cls.tmp.name)/"heun"
        build(cls.engine)

    def test_exchange_dmi_anisotropy_and_field_match_reference(self):
        rng=np.random.default_rng(610)
        a=rng.normal(size=(6,7,3))
        a/=np.linalg.norm(a,axis=-1,keepdims=True)
        for wrap_y in (True,False):
            with self.subTest(wrap_y=wrap_y):
                h=evolve(self.engine,a,field=4.3,temperature=0,dt=.002,horizon=0,cadence=.002,
                         periodic=wrap_y,rng_seed=1,mode="field")
                _,g=TriangularLattice(7,6,(True,wrap_y)).energy_gradient(a,MAT,4.3)
                np.testing.assert_allclose(h,-g/(3*MU_B_MEV_PER_T),rtol=3e-13,atol=3e-13)

    def test_single_spin_precession_second_order(self):
        a=np.array([[[1.,0.,0.]]])
        B,t=5.,5.
        expected=np.array([np.cos(GAMMA*B*t),np.sin(GAMMA*B*t),0])
        actual=[evolve(self.engine,a,field=B,temperature=0,dt=dt,horizon=t,cadence=t,
                       rng_seed=1,material=FREE,damping=0)[-1,0,0] for dt in (.04,.02,.01)]
        err=np.linalg.norm(np.asarray(actual)-expected,axis=1)
        self.assertTrue(np.all(err[:-1]/err[1:]>3.9))
        self.assertLess(err[-1],1e-4)

    def test_energy_decreases_with_damping_in_zero_noise(self):
        rng=np.random.default_rng(42)
        a=rng.normal(size=(6,7,3))
        a/=np.linalg.norm(a,axis=-1,keepdims=True)
        trace=evolve(self.engine,a,field=4,temperature=0,dt=.001,horizon=.5,cadence=.01,rng_seed=3)
        L=TriangularLattice(7,6,True)
        energies=[L.energy_gradient(x,MAT,4)[0].total_mev for x in trace]
        self.assertTrue(np.all(np.diff(energies)<0))

    def test_zeeman_boltzmann_equilibrium(self):
        # Independent uncoupled unit spins: p(s_z) proportional to exp(beta*mu*B*s_z).
        a=np.tile(np.array([1.,0.,0.]),(16,32,1))
        B,T=8.,12.
        eta=3*MU_B_MEV_PER_T*B/(KB*T)
        expected_mean=1/np.tanh(eta)-1/eta
        cdf=lambda z: (np.exp(eta*z)-np.exp(-eta))/(np.exp(eta)-np.exp(-eta))
        data=[]
        for dt, sub in ((.004,2),(.002,1)):
            out=evolve(self.engine,a,field=B,temperature=T,dt=dt,horizon=40,cadence=40,
                       rng_seed=456,noise_substeps=sub,material=FREE,damping=.5)
            z=out[-1,...,2].ravel()
            ks=kstest(z,cdf)
            data.append(dict(dt_ps=dt,sampled_mean=float(z.mean()),ks_D=float(ks.statistic),
                             ks_p_value=float(ks.pvalue)))
            self.assertLess(abs(z.mean()-expected_mean),.06)
            self.assertLess(ks.statistic,.07)
        print("Boltzmann spin equilibrium",json.dumps(dict(expected_mean=expected_mean, rows=data)))

    def test_same_seed_reproducible(self):
        a=np.tile(np.array([1.,0.,0.]),(3,4,1))
        f=lambda seed: evolve(self.engine,a,field=4,temperature=20,dt=.002,horizon=.1, cadence=.02,
                              rng_seed=seed, noise_substeps=2)
        np.testing.assert_array_equal(f(45),f(45))
        self.assertGreater(np.linalg.norm(f(45)-f(46)),.01)

    def test_loss_requires_persistence_and_censors(self):
        self.assertEqual(loss([-1,0,-1,0,0,0,0],.4),dict(observed=False,time_ps=.4))
        row=loss([-1,-1,0,0,0,0,0,0,-1],.4)
        self.assertTrue(row["observed"])
        self.assertEqual(row["loss_bracket_ps"],[.4,.8])
        self.assertAlmostEqual(row["confirmed_at_ps"],2.8)

    def test_survival_ties_counts_and_finite_endpoint_bounds(self):
        a=survival([dict(time_ps=i, observed=o) for i,o in [(1,True),(2,True),(2,False),(3,False)]])
        self.assertEqual([v["risk"] for v in a],[4,3,1])
        self.assertEqual([v["survival"] for v in a],[.75,.5,.5])
        self.assertLess(a[1]["ci95"][0],.5)
        self.assertGreater(a[1]["ci95"][1],.5)
        self.assertGreater(endpoint_interval(0,8)[1],.3)
        self.assertLess(endpoint_interval(8,8)[0],.7)


if __name__=="__main__":
    unittest.main()

"""Analytic and independent-program tests for the varying-field integrator."""
from pathlib import Path
import tempfile
import unittest

import numpy as np

from current_gate import Driver, GAMMA, load_kernel
from flight_field_gate import library


class DriveTests(unittest.TestCase):
    def test_linear_ramp_matches_exact_one_spin_dynamics(self):
        b0,b1=4.,8.
        duration=3.
        indices=np.empty(0,dtype=np.int32)
        axes=np.empty((0,3),dtype=np.float64)
        args=(1,0,indices,indices,axes)
        with tempfile.TemporaryDirectory() as d:
            lib=library(Path(d)/"field.so")
            for alpha in (0.,.1):
                mu=.1736514
                pars=np.array([0.,0.,0.,0.,mu,GAMMA,alpha,0.,0.,1.,0.])
                theta=GAMMA*duration*(b0+b1)/(2*(1+alpha**2))
                z=np.tanh(alpha*theta)
                expected=np.sqrt(1-z*z)*np.cos(theta),np.sqrt(1-z*z)*np.sin(theta),z
                errors=[]
                for dt in (.02,.01,.005):
                    a = np.array([[1.,0.,0.]])
                    error=lib.flight_field_integrate(*args,pars,a,dt,round(duration/dt),b0,b1)
                    errors.append(np.linalg.norm(a[0]-expected))
                    self.assertLess(error,1e-10)
                self.assertLess(errors[-1],1e-10)
                self.assertGreater(min(x/y for x,y in zip(errors[:-1],errors[1:])),14.)

    def test_constant_field_matches_existing_kernel(self):
        from src.atomistic import TriangularLattice
        L=TriangularLattice(9,8,True)
        rng=np.random.default_rng(611)
        a=rng.normal(size=(8,9,3))
        a/=np.linalg.norm(a,axis=-1,keepdims=True)
        b=a.copy()
        with tempfile.TemporaryDirectory() as d:
            direct=load_kernel(Path(d)/"current.so")
            waveform=library(Path(d)/"field.so")
            driver=Driver(L,direct,bias=8.)
            driver.advance(a,0.,.001,73)
            waveform.flight_field_integrate(*driver.kernel_args,driver.parameters(0.),b,.001,73,8.,8.)
        np.testing.assert_array_equal(a,b)


if __name__=="__main__":
    unittest.main()

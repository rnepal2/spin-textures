import unittest
import numpy as np
from one_dim import obj, normalize, tensor, uniform, min1, TAU

class ProfileChecks(unittest.TestCase):
    d=tensor('rashba')[:,0]
    def test_analytic_zero_field_and_pitch(self):
        p=TAU*np.arange(65)/65
        m=np.c_[np.sin(p),0*p,-np.cos(p)]
        e,s=obj(m,0.,0.,self.d,False)
        self.assertAlmostEqual(e,-.5,places=12)
        self.assertAlmostEqual(abs(1/s),TAU,places=12)
    def test_gradient_envelope(self):
        p=TAU*np.arange(65)/65
        m=np.c_[np.sin(p),.17*np.cos(2*p),-np.cos(p)]
        m=normalize(m)[0]
        dm=np.c_[.31*np.cos(p),np.sin(2*p),.09*np.cos(p)]
        dm-=(dm*m).sum(axis=1,keepdims=True)*m
        eps=1e-5
        e0=obj(normalize(m-eps*dm)[0],.75,.32,self.d,False)[0]
        e1=obj(normalize(m+eps*dm)[0],.75,.32,self.d,False)[0]
        g=obj(m,.75,.32,self.d)[1]
        self.assertAlmostEqual((e1-e0)/(2*eps),np.mean(np.sum(g*dm,axis=1)),places=8)
    def test_uniform_instability_witness(self):
        a,h=1.5,1.4
        z=uniform(a,h)['mean_nz']; y=np.sqrt(1-z*z)
        p=TAU*np.arange(65)/65
        m=normalize(np.tile([0.,y,z],(65,1))+.08*np.c_[np.cos(p),z*np.sin(p),-y*np.sin(p)])[0]
        _,r=min1(m,a,h,self.d)
        self.assertLess(r['energy'],uniform(a,h)['energy']-1e-3)

if __name__=='__main__':unittest.main()

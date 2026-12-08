import unittest
import numpy as np
from run import bath_at
from analyze import estimate,summ

class ProfileTest(unittest.TestCase):
    def test_same_short_profile_repeated_in_larger_box(self):
        s=bath_at(36,36,3.,13.125,+1)
        l=bath_at(72,36,3.,13.125,+1)
        np.testing.assert_allclose(s,l[:36,:36],atol=1e-13,rtol=0)
        np.testing.assert_allclose(s,l[36:,:36],atol=1e-13,rtol=0)
    def test_both_periods_have_same_slope_opposite_sign_and_mean(self):
        for period in 36,72:
            center=26.37
            a=bath_at(72,period,3.,center,1)
            b=bath_at(72,period,3.,center,-1)
            np.testing.assert_allclose(a+b,50.,atol=1e-13)
            self.assertAlmostEqual(float(a.mean()),25.)
            h=1e-4
            finite=(bath_at(72,period,3.,center+h,1)-bath_at(72,period,3.,center-h,1))/(2*h)
            exact=-(np.pi/6.)*np.cos(2*np.pi*(np.arange(72)-center)/period)
            np.testing.assert_allclose(finite[:,0],exact,atol=1e-10)
    def test_estimator_follows_known_shift(self):
        m=np.array(estimate([[1,2],[1,5],[1,8]]))
        np.testing.assert_array_equal(m[0],[1,1,1])
        self.assertAlmostEqual(m[1,0],5.)
        self.assertAlmostEqual((m[1,1]+m[1,2])/2,5.)
    def test_drift_pairs_cancel_uniform_noise(self):
        rows=[]
        for seed,wandering in enumerate([-4.,5.,1.]):
            for sign in [-1,0,1]:
                rows.append(dict(dt_ps=.002,seed=seed,period_rows=36 if sign else 0,sign=sign,
                                 trace=[[-1.,0,0]]+[[-1.,wandering,wandering+sign]]*5,
                                 observed=False,time_ps=3,max_spin_norm_error=0))
        data=summ(dict(periods=[36],duration_ps=5,rows=rows,amp36_K=3.,slope_K_nm=2.22))[('0.002',36)]
        np.testing.assert_array_equal(data['odd'][-1],[[0.,0.,0.],[1.,1.,1.]])
        np.testing.assert_array_equal(data['even_minus_uniform'][-1],0.)
        assert data['complete'][-1]==3 and data['losses']['uniform']['count']==0

if __name__=='__main__': unittest.main()

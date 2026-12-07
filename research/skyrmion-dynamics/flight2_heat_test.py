"""Tests for fixed-design trajectory bookkeeping and endpoint visualization."""
import unittest

import numpy as np

from flight2_heat_run import key, plan
from flight2_heat_plot import counts, edges, supported_contour
from flight2_heat_audit import endpoint
from research_palette import apply_mpl
from matplotlib import pyplot as plt

class FixedDesign(unittest.TestCase):
    def test_seed_match_only_for_paired_timestep(self):
        mapping={}
        for n,b,t,dt,num,role in plan(24):
            for i in range(num):
                s=key(n,b,t,dt,role,i)
                mapping.setdefault(s,[]).append((n,b,t,dt,role))
        for cases in mapping.values():
            if len(cases)!=1:
                self.assertEqual(len(cases),2)
                self.assertEqual(cases[0][:3],cases[1][:3])
                self.assertEqual({c[-1] for c in cases},{'primary','paired_dt'})
        self.assertEqual(sum(len(c) for c in mapping.values()),895)
        self.assertEqual(len(mapping),895-24)

    def test_window_does_not_count_censor_as_event(self):
        xs=[4.]; ys=[20.]
        cells={(4.,20.):{'runs':[{'observed':True,'time_ps':6.0000000001},
                                {'observed':True,'time_ps':12.4},
                                {'observed':False,'time_ps':18.}]}}
        self.assertEqual([int(counts(cells,xs,ys,t)[0,0]) for t in [6.,12.,18.]],[1,1,2])

    def test_contour_abstains_with_uncertainty_or_saddle(self):
        fig,ax=plt.subplots()
        coords=np.array([1,2])
        self.assertEqual(supported_contour(ax,coords,coords,np.array([[0.,1.],[0.,1.]]),
                                           np.array([[-1,1],[-1,0]]),apply_mpl()),0)
        self.assertEqual(supported_contour(ax,coords,coords,np.array([[0.,1.],[1.,0.]]),
                                           np.array([[-1,1],[1,-1]]),apply_mpl()),0)
        self.assertEqual(supported_contour(ax,coords,coords,np.array([[0.,1.],[0.,1.]]),
                                           np.array([[-1,1],[-1,1]]),apply_mpl()),1)
        plt.close(fig)

    def test_exact_interval_simultaneous_vs_pointwise(self):
        lo,hi=endpoint(14,24)
        lower,upper=endpoint(14,24,.05/35)
        self.assertLess(lower,lo)
        self.assertGreater(upper,hi)
        self.assertLess(upper,1)
        self.assertGreater(endpoint(0,24)[1],.1)
        np.testing.assert_equal(edges(np.array([4,5,6,6.5])),[3.5,4.5,5.5,6.25,6.75])

if __name__=='__main__':
    unittest.main()

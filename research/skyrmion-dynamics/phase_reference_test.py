"""Run with python -m unittest discover research/skyrmion-dynamics -p 'phase_*test.py'."""
import unittest

import numpy as np

from phase_reference import (
    cone_profile, cone_x, cycloid, cycloid_spectral_check, helix_zero,
    periodic_energy, tensor, uniform,
)


class PhaseReferenceTests(unittest.TestCase):
    def test_uniform_field_sign_and_tilt(self):
        self.assertAlmostEqual(uniform(-.4,.3)["energy"], -.7)
        self.assertEqual(uniform(-.4,.3)["mean_nz"], -1.)
        self.assertAlmostEqual(uniform(1.5,1.)["energy"], -1/6)
        self.assertAlmostEqual(uniform(1.5,1.)["mean_nz"], -1/3)
        self.assertAlmostEqual(uniform(.6,1.2)["energy"], -.6)
        self.assertFalse(uniform(.6,1.2)["tilted"])

    def test_zero_field_normalization(self):
        for k,strength in (("rashba",1.),("dresselhaus",1.),
                           ("mixed_5_to_1",6/np.sqrt(26)),("tilted_atan_0p1",1.)):
            t = tensor(k)
            q = helix_zero(t)
            self.assertAlmostEqual(q["dmi_strength"],strength,places=13)
            self.assertAlmostEqual(q["energy"],-.5*strength**2,places=13)
            self.assertAlmostEqual(q["pitch"],2*np.pi/strength,places=13)
            # A first-derivative operator sign error would fail this check.
            con = cone_x(0.,0.,t[:,0])
            e = periodic_energy(cone_profile(con),0.,0.,t,(con["pitch"],1.))
            self.assertAlmostEqual(e,q["energy"],places=12)

    def test_sine_gordon_critical_field_and_dilation(self):
        for strength in (1., 6/np.sqrt(26)):
            hcrit = (np.pi * strength/4)**2
            self.assertAlmostEqual(cycloid(0.,hcrit,strength).isolated_turn_excess,0.,places=10)
            below = cycloid(0.,.98*hcrit,strength)
            self.assertLess(below.energy,uniform(0.,.98*hcrit)["energy"])
            self.assertGreater(below.pitch,cycloid(0.,.8*hcrit,strength).pitch)
            self.assertIsNone(cycloid(0.,1.02*hcrit,strength).pitch)

    def test_spectral_checks(self):
        models = [("rashba",0),("mixed_5_to_1",0),("tilted_atan_0p1",1)]
        for kind, axis in models:
            t = tensor(kind)
            ay = cycloid(0.,.6,np.linalg.norm(t[:,axis]))
            check = cycloid_spectral_check(0.,.6,t,axis,ay)
            self.assertAlmostEqual(check["pitch_rebuilt"],ay.pitch,places=10)
            self.assertAlmostEqual(check["density_at_grid_size"]["256"],ay.energy,places=8)
        t = tensor("tilted_atan_0p1")
        con = cone_x(1.5,1.,t[:,0])
        self.assertLess(con["energy"],uniform(1.5,1.)["energy"]-.01)
        self.assertAlmostEqual(periodic_energy(cone_profile(con),1.5,1.,t,(con["pitch"],1.)),
                               con["energy"],places=12)

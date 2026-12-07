"""Scientific-gating checks for the phase reproduction result."""
from pathlib import Path
import json
import unittest

import numpy as np

from phase_reproduction import compile_record, fourier_character


class PhaseReproductionTests(unittest.TestCase):
    def test_fourier_pitch_and_half_translation(self):
        k = 23
        x = 4*np.pi*np.arange(k)/k
        spins = np.tile(np.stack([np.sin(x),np.zeros(k),np.cos(x)],axis=-1)[None,:,:],(k,1,1))
        diag = fourier_character(spins,(4*np.pi,2*np.pi))
        peak = diag["strongest_mode_pairs"][0]
        self.assertEqual(peak["index"],[2,0])
        self.assertAlmostEqual(peak["physical_wave"][0],1.)
        self.assertLess(diag["relative_power_in_modes_negated_by_half_shift"]["x"],1e-25)

    def test_saved_candidate_bracket(self):
        p = Path(__file__).with_name("results")/"phase-reproduction.json"
        r = json.loads(p.read_text())
        cut = r["pure_A_sJ_over_D_squared_zero"]
        rebuilt = compile_record(cut["points"],r["mixed_5_to_1_published_examples"],
                                 r["native_grid_additional_seed_diagnostics"])
        self.assertEqual(rebuilt, r)
        self.assertEqual(cut["sign_changing_candidate_brackets"],[[.23,.231]])
        cut["points"][1]["candidate_summary"]["SkX"]["passed_seeded_candidate_checks"] = False
        with self.assertRaises(RuntimeError):
            compile_record(cut["points"],[],{})

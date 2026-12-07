"""Check classification logic and reproduce earlier reported 8 T controls."""
import tempfile
from pathlib import Path
import unittest

from flight2_field_export import audit
from flight2_field_map import new_crossings
from flight_field_gate import initialize, library, run


class TestBulkMap(unittest.TestCase):
    def test_all_adjacent_flips_and_no_unknown_interpolation(self):
        def rows(*labels):
            return [dict(pulse_window_ps=i,outcome=label) for i,label in enumerate(labels,1)]
        self.assertEqual(new_crossings(rows("retained","lost","retained","lost")),[(1,2),(2,3),(3,4)])
        self.assertEqual(new_crossings(rows("retained","unresolved","lost")),[])

    def test_export_reports_both_boundary_directions_and_refinement(self):
        def row(peak,width,state):
            return dict(peak_T=peak,pulse_window_ps=width,size=48,dt_ps=.002,recovery_ps=10.,initial_sha256="match",
                        outcome=state,max_preprojection_norm_error=0,max_energy_increase_fixed_field_meV=0,
                        sampled_jump_brackets_ps=[[1.1,1.2]] if state=="lost" else [])
        records=[row(7.,2.,"lost"),row(7.,1.,"retained"),row(8.,1.,"lost"),row(7.,3.,"retained")]
        report=audit(records)
        self.assertEqual([a["outcomes"] for a in report["observed_intervals"]],[["retained","lost"],["lost","retained"]])
        self.assertEqual(report["amplitude_intervals"][0]["peaks_T"],[7.,8.])
        with self.assertRaises(AssertionError):
            audit([*records,records[0]])

    def test_known_bulk_outcomes(self):
        L,a=initialize(48)
        with tempfile.TemporaryDirectory() as tmp:
            lib=library(Path(tmp)/"rk.so")
            small,_=run(lib,L,a,.002,0.,1.0,8.,cadence=.1)
            large,_=run(lib,L,a,.002,0.,1.25,8.,cadence=.1)
        self.assertEqual(small["outcome"],"retained")
        self.assertEqual(large["outcome"],"lost")
        bounds=large["sampled_jump_brackets_ps"][0]
        self.assertGreaterEqual(bounds[0],1.25)
        self.assertLess(bounds[-1],2.)


if __name__=="__main__":
    unittest.main()

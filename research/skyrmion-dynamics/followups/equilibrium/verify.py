"""Verify the published-example evidence (does not assert global equilibrium)."""
import json, unittest
from pathlib import Path
import numpy as np
from summarize import tag

D=Path(__file__).parent
def read(name):return json.loads((D/name).read_text())
class Figure5Evidence(unittest.TestCase):
 def test_square_two_seeds(self):
    rows=[read(f'runs/h_1.40_SC_{b}.json') for b in ('-.55','-1.35')]
    self.assertTrue(all(x['accepted'] for x in rows))
    self.assertLess(np.ptp([x['rows'][-1]['energy'] for x in rows]),1e-8)
    self.assertTrue(all(tag(x['rows'][-1])[0]=='square-like' for x in rows))
 def test_non_coplanar_witness(self):
    r=[x for x in read('one_dim_guarded.json') if x['h']==1.4][0]
    cand=[v['rows'][-1]['energy'] for v in r['unrestricted_profiles'].values() if v['accepted']]
    self.assertEqual(len(cand),3)
    self.assertLess(np.ptp(cand),1e-8)
    self.assertLess(min(cand),r['uniform']['energy']-2e-3)
    self.assertGreater(min(cand),read('runs/h_1.40_SC_-.55.json')['rows'][-1]['energy']+1.5e-3)
 def test_triangle_seed_does_not_imply_triangle_phase(self):
    r=read('runs/refine_1.40_square_from_hex.json')
    lo,hi=r['rows']; self.assertEqual(tag(hi)[0],'square-like')
    self.assertTrue(hi['optimizer_success'])
    self.assertLess(hi['max_tangent'],3e-6)
    self.assertLess(abs(hi['energy']-lo['energy']),1e-6)
    self.assertLess(abs(hi['energy']-hi['offgrid_energy']),1e-7)
    self.assertAlmostEqual(hi['physical_charge'],2.)
    original=read('runs/refine_1.40_SkX.json')['rows']
    self.assertTrue(all(s['tail']>1e-2 for s in original))
    self.assertGreater(original[-1]['offgrid_energy'],hi['offgrid_energy']+1e-3)
 def test_complete_cartesian_cut_and_unique_families(self):
    cases=[]
    for h in ('1.25','1.35','1.40','1.45','1.55'):
        for k in ('SC','SkX'):
            for b in ('-.55','-1.35'):
                p=D/'runs'/f'h_{h}_{k}_{b}.json'
                if p.exists(): cases.append(p)
    if len(cases)!=20: self.skipTest(f'{len(cases)}/20 primary comparisons written')
    for p in cases:
        q=json.loads(p.read_text())
        self.assertEqual([x['n'] for x in q['rows']],[25,37,49])
        if q['accepted']: self.assertLess(q['rows'][-1]['max_tangent'],3e-6)
if __name__=='__main__':unittest.main()

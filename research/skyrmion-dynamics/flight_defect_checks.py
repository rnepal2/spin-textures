"""Focused local-K Hessian checks and saved evidence validation."""
import json
import unittest
from pathlib import Path

import numpy as np

from defect_gate import normalize, patch
from flight_defect_saddle import force, hessian
from src.atomistic import TriangularLattice


class DefectSaddleChecks(unittest.TestCase):
    def test_local_K_hessian_off_stationarity(self):
        L=TriangularLattice(8,8,True)
        r=np.random.default_rng(198)
        a=normalize(r.normal(size=(8,8,3)))
        dk=patch(8,(4+1/3,4+1/3),-.375,.85)
        H,u,g=hessian(L,a,4,dk)
        v=r.normal(size=H.shape[0])
        v/=np.linalg.norm(v)
        m=np.einsum('nia,na->ni',u,v.reshape(-1,2)).reshape(a.shape)
        ep=2e-3
        e=force(L,a,4,dk)[0]
        lo,hi=(force(L,normalize(a+sign*ep*m),4,dk)[0] for sign in [-1,1])
        self.assertLess(abs((hi-lo)/(2*ep)-g@v),1e-5)
        self.assertLess(abs((hi+lo-2*e)/ep**2-v@(H@v)),1e-4)

    def test_saved_barriers_and_descents(self):
        root=Path(__file__).parent/'results'
        d=json.loads((root/'flight_defect_saddle.json').read_text())
        self.assertEqual(len(d['cases']),8)
        rows={n:[] for n in (48,64)}
        for r in d['cases']:
            self.assertEqual(r['status'],'validated_centered_index_one')
            self.assertEqual({z['result'] for z in r['downhill']},{'retained','uniform'})
            self.assertLess(r['lowest_eigenvalues_meV'][0],-.01)
            self.assertGreater(r['lowest_eigenvalues_meV'][1],0.)
            self.assertLess(r['residual_meV'],3e-7)
            self.assertAlmostEqual(r['barrier_meV'],r['energy_meV']-r['min_energy_meV'],places=10)
            rows[r['size']].append(r['barrier_meV'])
        np.testing.assert_allclose(rows[48],rows[64],rtol=0,atol=4e-5)
        self.assertTrue(np.all(np.diff(rows[48])>0))

    def test_quasistatic_reproduction(self):
        root=Path(__file__).parent/'results'
        f=lambda suffix: json.loads((root/f'flight_defect_weak_families{suffix}.json').read_text())
        for r48,r64 in zip(f('')['cases'],f('_64')['cases']):
            self.assertEqual(r48['delta_K_peak_meV'],r64['delta_K_peak_meV'])
            for r in [r48,r64]:
                self.assertTrue(all(x['result']=='retained' and x['core_offset_nm']<.001
                                    for x in r['relaxed']))
                c=r['field_continuation']
                self.assertEqual(c['status'],'bracketed')
                self.assertGreater(c['last_retained_hessian']['lowest_eigenvalues_meV'][0],0)
            self.assertEqual(r48['field_continuation']['bracket_T'],r64['field_continuation']['bracket_T'])


if __name__=='__main__':
    unittest.main()

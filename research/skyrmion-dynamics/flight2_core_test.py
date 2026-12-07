"""Known-route and null tests for the discrete space–time/core audit."""
import unittest
import numpy as np
from flight2_core_audit import Prisms, A, TriangularLattice, wrap


def field(P, center, radius):
    i=wrap(P.i-center[0],P.L.nx,P.L.periodic[0])
    j=wrap(P.j-center[1],P.L.ny,P.L.periodic[1])
    x,y=A*(i+j/2),A*j*np.sqrt(3)/2
    phase=np.arctan2(y,x)
    r=np.hypot(x,y)
    theta=np.pi*np.maximum(0,1-r/radius)**2
    a=np.column_stack((np.cos(phase)*np.sin(theta),np.sin(phase)*np.sin(theta),np.cos(theta)))
    return a.reshape(P.L.ny,P.L.nx,3)


class RouteTests(unittest.TestCase):
    def test_null(self):
        P=Prisms(TriangularLattice(32,32,(True,False)))
        a=field(P,(12.3,13.4),2)
        rec=P.run([a,a],[0,1])['trace']
        self.assertAlmostEqual(rec[-1]['flux'],0)
        self.assertEqual(rec[-1]['prisms'],[0]*6)
        flat=np.broadcast_to((0,0,1),a.shape)
        self.assertIsNone(P.run([flat],[0])['trace'][0]['core'])

    def test_open_edge_escape(self):
        P=Prisms(TriangularLattice(48,48,(True,False)))
        centers=np.linspace(14.4,-14.4,250)
        res=P.run([field(P,(24.3,c),2.5) for c in centers],np.arange(len(centers)))
        a,b=res['trace'][0],res['trace'][-1]
        self.assertAlmostEqual(a['Q'],-1)
        self.assertAlmostEqual(b['Q'],0)
        self.assertAlmostEqual(b['flux'],-1)
        self.assertAlmostEqual(b['alt_flux'],-1)
        self.assertTrue(all(abs(x['balance'])<1e-8 for x in res['trace']))
        self.assertTrue(any(x['core'] and x['core']['edge_touch'] for x in res['trace']))
        self.assertTrue(all(x['prisms']==[0]*6 for x in res['trace']))

    def test_periodic_seam_is_not_an_open_edge(self):
        P=Prisms(TriangularLattice(32,32,(True,True)))
        centers=np.linspace(28.3,36.3,70)
        res=P.run([field(P,(i,19.4),2) for i in centers],np.arange(len(centers)))
        for s in res['trace']:
            self.assertAlmostEqual(s['Q'],-1)
            self.assertAlmostEqual(s['flux'],0)
            self.assertEqual(s['prisms'],[0]*6)
            self.assertFalse(s['core']['edge_touch'])

    def test_interior_change(self):
        P=Prisms(TriangularLattice(48,48,(True,False)))
        r=np.linspace(2.5,.15,100)
        res=P.run([field(P,(24.3,24.3),s) for s in r],np.arange(len(r)))
        a,b=res['trace'][0],res['trace'][-1]
        self.assertAlmostEqual(a['Q'],-1)
        self.assertAlmostEqual(b['Q'],0)
        self.assertAlmostEqual(b['flux'],0)
        self.assertEqual(sum(x['prisms'][1] for x in res['trace']),1)
        self.assertEqual(sum(x['alt_prisms'][1] for x in res['trace']),1)
        self.assertEqual(sum(x['prisms'][2] for x in res['trace']),0)
        self.assertEqual(sum(x['prisms'][5] for x in res['trace']),1)

if __name__=='__main__': unittest.main()

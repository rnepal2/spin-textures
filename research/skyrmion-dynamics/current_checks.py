"""Numerical fixtures for E4, independent of the Spirit relaxation step."""
import tempfile
import unittest
from pathlib import Path

import numpy as np

from current_gate import audit, boundary_q, load_kernel
from src.atomistic import TriangularLattice


class CurrentTests(unittest.TestCase):
    def test_compiled_kernel_against_reference_and_exact_solution(self):
        with tempfile.TemporaryDirectory() as d:
            confirmed = audit(load_kernel(Path(d)/"lib-current.so"))
        self.assertLess(confirmed["torque_only_exact_solution_error"], 1e-12)
        self.assertEqual(len(confirmed["random_lattice_cases"]), 10)

    def test_flux_audits_escape_at_either_edge(self):
        L = TriangularLattice(24,24,(True,False))
        yy,xx = np.indices((L.ny,L.nx),dtype=float)

        def frame(center_j):
            dy = np.sqrt(3)/2*(yy-center_j)
            dx = (xx-L.nx/2+(yy-center_j)/2+L.nx/2) % L.nx-L.nx/2
            r = np.hypot(dx,dy)
            theta = np.pi*np.clip((4.0-r)/3,0,1)
            phi = np.arctan2(dy,dx)
            return np.stack((np.sin(theta)*np.cos(phi), np.sin(theta)*np.sin(phi),
                             np.cos(theta)),axis=-1)

        for destination in (-8,31):
            frames = [frame(y) for y in np.linspace(11.5,destination,121)]
            charge = [L.charge(x) for x in frames]
            np.testing.assert_allclose(charge[0],-1.,atol=1e-12)
            np.testing.assert_allclose(charge[-1],0.,atol=1e-12)
            flux = np.cumsum([0.] + [boundary_q(x,y) for x,y in zip(frames,frames[1:])])
            np.testing.assert_allclose(np.array(charge)-charge[0]+flux,0.,atol=2e-12)


if __name__ == "__main__":
    unittest.main()

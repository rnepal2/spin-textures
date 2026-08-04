from __future__ import annotations

import unittest

from spin_textures.models import TextureParams
from spin_textures.textures import generate_texture
from spin_textures.topology import compute_topology


class TopologicalChargeTests(unittest.TestCase):
    def texture(self, kind: str):
        grid = generate_texture(kind, TextureParams(), size=91, extent=1.35)
        return grid, compute_topology(grid, extent=1.35).solid_angle_q

    def charge(self, kind: str) -> float:
        return self.texture(kind)[1]

    def test_skyrmion_sign_matches_positive_core_polarity(self) -> None:
        grid, charge = self.texture("skyrmion")
        self.assertGreater(grid[len(grid) // 2][len(grid) // 2].nz, 0.99)
        self.assertAlmostEqual(charge, 1.0, delta=0.2)

    def test_antiskyrmion_has_opposite_charge_at_fixed_polarity(self) -> None:
        self.assertAlmostEqual(self.charge("antiskyrmion"), -1.0, delta=0.2)

    def test_meron_sign_matches_positive_core_polarity(self) -> None:
        self.assertAlmostEqual(self.charge("meron"), 0.5, delta=0.2)

    def test_bimeron_preserves_skyrmion_charge_under_spin_rotation(self) -> None:
        self.assertAlmostEqual(self.charge("bimeron"), 1.0, delta=0.25)

    def test_reversing_core_polarity_reverses_charge(self) -> None:
        grid = generate_texture("skyrmion", TextureParams(polarity=-1), size=91, extent=1.35)
        self.assertAlmostEqual(compute_topology(grid, extent=1.35).solid_angle_q, -1.0, delta=0.2)

    def test_skyrmionium_is_topologically_trivial(self) -> None:
        self.assertAlmostEqual(self.charge("skyrmionium"), 0.0, delta=0.2)


if __name__ == "__main__":
    unittest.main()

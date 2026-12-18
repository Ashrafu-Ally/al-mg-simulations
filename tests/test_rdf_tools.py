import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "NPT"))

import rdf_tools as rdf  # noqa: E402


class RDFTests(unittest.TestCase):
    def test_partial_rdf_channels_and_shapes(self):
        positions = [
            [1.0, 1.0, 1.0],
            [2.0, 1.0, 1.0],
            [1.0, 3.0, 1.0],
            [4.0, 4.0, 4.0],
        ]
        species = ["Al", "Al", "Mg", "Mg"]
        r, curves = rdf.rdf_frame(positions, species, L=10.0, r_max=4.0, nbins=40)

        self.assertEqual(len(r), 40)
        self.assertEqual(set(curves), {"total", "Al-Al", "Al-Mg", "Mg-Mg"})
        for curve in curves.values():
            self.assertEqual(len(curve), 40)
            self.assertTrue(__import__("numpy").isfinite(curve).all())

    def test_rdf_is_invariant_to_periodic_translation(self):
        import numpy as np

        positions = np.array([[0.1, 0.2, 0.3], [9.9, 0.2, 0.3], [4.0, 4.0, 4.0]])
        species = ["Al", "Mg", "Al"]
        _, original = rdf.rdf_frame(positions, species, L=10.0, r_max=4.0, nbins=40)
        _, shifted = rdf.rdf_frame((positions + [3.0, 2.0, 1.0]) % 10.0, species,
                                   L=10.0, r_max=4.0, nbins=40)

        for key in original:
            np.testing.assert_allclose(original[key], shifted[key])


if __name__ == "__main__":
    unittest.main()

import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "NPT"))

import glass_protocol as protocol  # noqa: E402


class CompositionTests(unittest.TestCase):
    def test_pure_end_members(self):
        self.assertEqual(protocol.composition_counts(100.0, 108), (108, 0))
        self.assertEqual(protocol.composition_counts(0.0, 108), (0, 108))

    def test_weight_fraction_is_converted_to_atom_counts(self):
        n_al, n_mg = protocol.composition_counts(50.0, 1000)
        self.assertEqual(n_al + n_mg, 1000)
        actual_wt_al = (
            n_al * protocol.MASS["Al"]
            / (n_al * protocol.MASS["Al"] + n_mg * protocol.MASS["Mg"])
            * 100.0
        )
        self.assertAlmostEqual(actual_wt_al, 50.0, delta=0.1)

    def test_initial_cell_is_seed_reproducible(self):
        first = protocol.build_initial(50.0, n_side=3, vf_melt=1.18, seed=7)
        second = protocol.build_initial(50.0, n_side=3, vf_melt=1.18, seed=7)
        self.assertEqual(first[0], second[0])
        self.assertTrue((first[1] == second[1]).all())
        self.assertEqual(len(first[0]), 27)
        self.assertAlmostEqual(first[3], first[2] * 1.18 ** (1.0 / 3.0))


class ScheduleTests(unittest.TestCase):
    def setUp(self):
        self.schedule = protocol.Schedule(
            n_melt=10,
            n_quench=20,
            n_hold=5,
            t_hi=1500.0,
            t_lo=300.0,
            vf_hi=1.18,
            vf_lo=1.03,
            L0=20.0,
        )

    def test_stage_and_temperature_boundaries(self):
        self.assertEqual(self.schedule.stage(0), "melt")
        self.assertEqual(self.schedule.stage(10), "quench")
        self.assertEqual(self.schedule.stage(30), "hold")
        self.assertAlmostEqual(self.schedule.temperature(0), 1500.0)
        self.assertAlmostEqual(self.schedule.temperature(10), 1500.0)
        self.assertAlmostEqual(self.schedule.temperature(30), 300.0)
        self.assertAlmostEqual(self.schedule.temperature(35), 300.0)

    def test_rescale_preserves_total_steps(self):
        self.schedule.rescale(70)
        self.assertEqual(self.schedule.total, 70)
        self.assertGreater(self.schedule.n_melt, 0)
        self.assertGreater(self.schedule.n_quench, 0)
        self.assertGreater(self.schedule.n_hold, 0)


if __name__ == "__main__":
    unittest.main()

"""Additional frozen-benchmark tests, with no frequency search."""

import unittest
import sys

sys.path.append("../paper_revision_20261115/period_analysis")
import numpy as np
from verify import read, check
from models import law, K


class TestRelease(unittest.TestCase):
    def test_tables(self):
        check()

    def test_phase(self):
        a, b = law(np.deg2rad([0.0, 0.011, 20.0, 42.965]))
        for g in [-0.25, 0.15, 1.0]:
            dim = -K * np.log(a + g * b)
            self.assertEqual(dim[0], 0.0)
            self.assertTrue(np.all(dim[1:] > 0))

    def test_draft(self):
        from pathlib import Path

        p = Path("../paper_v9_gaia/plot/data/illustrated_periods.csv")
        if not p.exists():
            self.skipTest("Requires full checkout")
        d = {
            r["number"]: r
            for r in read("five_targets.csv")
            if r["series"] == "illustrated" and r["model"] == "A"
        }
        for row in read(p):
            for x, y in [
                ("P", "P_h"),
                ("sigma", "sigma_h"),
                ("Prot_candidate", "double_h"),
                ("Prot_sigma", "long_err"),
            ]:
                np.testing.assert_allclose(
                    float(d[row["number"]][y]), float(row[x]), rtol=1e-5
                )

    def test_five(self):
        rows = read("five_targets.csv")
        for r in rows:
            self.assertLess(float(r["delta_bic_odd_at_2P"]), 0)
            if r["model"] != "A":
                self.assertEqual(float(r["blind_folds"]), int(r["nights"]))
        self.assertEqual(
            [
                (r["number"], r["model"], r["series"])
                for r in rows
                if r["A_peak"] == "daily"
            ],
            [("159781", "B", "illustrated")],
        )


if __name__ == "__main__":
    unittest.main()

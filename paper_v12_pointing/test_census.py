"""Station regression tests using the pinned historical dependencies."""

import unittest
import numpy as np, pandas as pd
from census import votes, details, abc
from graph import canonical, legacy
from geometry import verify, raw
from heliolincrr.unknown_morphology import majority
from heliolincrr.pointing_check import check


def vote(a, b, flag=False):
    return {"catalog_bad": a, "psf_bad": b, "quality_bad": flag}


class Rules(unittest.TestCase):
    def test_missing(self):
        for length in range(3, 16):
            k = (2 * length + 2) // 3
            self.assertEqual(majority([True] * k + [None] * (length - k)), "abnormal")
            self.assertEqual(
                majority([True] * (k - 1) + [None] + [False] * (length - k)), "review"
            )
            self.assertEqual(
                majority([False] * (length - k + 1) + [None] * (k - 1)), "normal"
            )

    def test_independent(self):
        rows = [vote(True, False), vote(False, True), vote(False, False)]
        self.assertEqual(votes(rows)["decision"], "pass")
        rows = [vote(None, True), vote(None, True), vote(True, None)]
        self.assertEqual(votes(rows)["decision"], "reject")
        self.assertEqual(votes([vote(None, False)] * 3)["decision"], "unknown")
        flagged = votes([vote(True, None, True)] * 2 + [vote(False, None)])
        self.assertTrue(flagged["quality_only"])
        self.assertEqual(flagged["decision"], "reject")

    def test_keys(self):
        x = [("a", 3), ("b", 1), ("c", 1)]
        self.assertNotEqual(canonical("d", "n", x), canonical("d", "n", x[::-1]))
        self.assertEqual(legacy("d", x), legacy("d", x[::-1]))
        self.assertNotEqual(canonical("d", "n", x), canonical("e", "n", x))

    def test_counts(self):
        samples = []
        for code in "R":
            for s, p in [
                (True, False),
                (True, True),
                (False, True),
                (False, False),
                (None, False),
            ]:
                samples.append(
                    dict(test=code, automatic=False, **votes([vote(s, p)] * 3))
                )
        row = details(pd.DataFrame(samples), "test")
        self.assertEqual(list(abc(pd.DataFrame(samples)).values()), [5, 3, 1, 1])
        self.assertEqual((row["shape_only"], row["psf_only"], row["both"]), (1, 1, 1))

    def test_geometry(self):
        # A shift of five pixels is measurable. No extra epochs means no automatic cut.
        for dx in [4.999999, 5.0, 6.0]:
            a = np.array([-dx / 2, 0, dx / 2])
            meta = np.tile(
                [60000.0, 0, 0, 100.0, 100.0, 1 / 3600, 0, 0, 1 / 3600], (3, 1)
            )
            meta[:, 3] += a
            p = np.column_stack(
                [
                    np.arange(3),
                    np.ones(3),
                    100 - a,
                    np.full(3, 100.0),
                    (-2 * a / 3600) % 360,
                    np.zeros(3),
                    np.full(3, 18.0),
                    np.zeros(3),
                ]
            )
            args = p, meta, np.empty((0, 8))
            r = raw(*args)
            verify(r)
            self.assertEqual(r["status"], check(*args)["status"])
            self.assertEqual(r["status"], "possible" if dx >= 5 else "insufficient")


if __name__ == "__main__":
    unittest.main()

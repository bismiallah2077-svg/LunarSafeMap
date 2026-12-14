import sys
import unittest
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
import crater_robustness as cr


class RobustnessTests(unittest.TestCase):
    def test_majority_and_inclusive_threshold(self):
        base = {"ratio": ".1"}
        self.assertTrue(np.isnan(cr.change(base, {"valid": 2, "phases": 4})))
        self.assertAlmostEqual(cr.change(base, {"valid": 3, "phases": 4, "ratio": ".09"}), -.1)
        a = np.array([[1, 1, 0, 90, 80, 0, 0, 0, -.1, .1, np.nan]])
        x, y = cr.design(a, .1)
        np.testing.assert_array_equal(y, [1, 1, 0])
        self.assertEqual(x[0, 1], 0)

    def test_links_and_inverse(self):
        x = np.c_[np.ones(20), np.linspace(-1, 1, 20)]
        for link, (cdf, _) in cr.LINKS.items():
            beta = cr.fit(x, cdf(x @ [.3, 2.5]), link)
            np.testing.assert_allclose(beta, [.3, 2.5])
            self.assertAlmostEqual(cdf(beta[0]+beta[1]*np.log(cr.crossing(beta, link)/10)), .9)

    def test_holdout_excludes_all_scales(self):
        x = np.c_[np.ones(12), np.tile([-1, 0, 1], 4)]
        y = np.array([0., 1, 0, 1, 0, 1]*2)
        for link in cr.LINKS:
            p = cr.validation(x, y, np.arange(4), link)[0]
            changed = y.copy()
            changed[:3] = 1 - changed[:3]
            q = cr.validation(x, changed, np.arange(4), link)[0]
            np.testing.assert_allclose(p[:3], q[:3])


if __name__ == "__main__":
    unittest.main()

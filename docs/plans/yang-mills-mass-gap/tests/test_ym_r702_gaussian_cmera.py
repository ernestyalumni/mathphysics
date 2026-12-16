"""Offline test for the YM-R702 Gaussian cMERA calibration (CPU, numpy only, under a second).

Run: python3 -m unittest discover -s docs/plans/yang-mills-mass-gap/tests -p 'test_ym_r702*.py'
"""
import importlib.util
import math
import pathlib
import unittest

PLAN = pathlib.Path(__file__).resolve().parents[1]
SCRIPT = PLAN / "ledger" / "evidence" / "YM-R702" / "gaussian_cmera.py"


def load():
    spec = importlib.util.spec_from_file_location("ym_r702_gaussian_cmera", SCRIPT)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


g = load()


class GaussianCmeraCalibration(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.out = g.run()

    def test_all_internal_cross_checks(self):
        self.assertTrue(g.check(self.out))

    def test_closed_form_optimum_is_exact_below_cutoff(self):
        self.assertLess(self.out["A"], 1e-12)
        self.assertLess(abs(self.out["B_exact"]), 1e-9)

    def test_variational_excess_converges_fourth_order(self):
        vals = [v for _, v, _ in self.out["B"]]
        for coarse, fine in zip(vals[2:], vals[3:]):
            self.assertGreater(coarse / fine, 12.0)
            self.assertLess(coarse / fine, 20.0)

    def test_optimised_chi_tracks_eq43_bin_average(self):
        errs = [e for _, _, e in self.out["B"]]
        self.assertLess(errs[-1], 1e-3)
        self.assertTrue(all(b < a for a, b in zip(errs[1:], errs[2:])))

    def test_two_point_function_has_power_law_cutoff_tail(self):
        x, ge, _, gc, _, tail = self.out["C"][-1]
        self.assertEqual(x, 16.0)
        self.assertAlmostEqual((gc - ge) / tail, 1.0, delta=0.01)
        self.assertGreater((gc - ge) / ge, 100.0)

    def test_exact_propagator_matches_bessel_value(self):
        # K_0(1) = 0.42102443824070833 (standard tabulated value).
        self.assertAlmostEqual(g.g_exact(1.0) * 2 * math.pi, 0.42102443824070833, places=12)

    def test_uv_excess_grows_like_cube_of_regulator(self):
        (k1, e1, _), (k2, e2, _), (k3, e3, _) = self.out["D"]
        # (eps - M)^2 ~ k^2 at large k, so the excess grows towards K^3; doubling K multiplies it by close to 8 or more.
        self.assertGreater(e2, e1)
        self.assertGreater(e3 / e2, 8.0)
        self.assertLess(e3 / e2, 16.0)


if __name__ == "__main__":
    unittest.main()

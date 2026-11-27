# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2). Made with AI agents working in MV2's name.
"""Unit tests for rpt_grade (standard library only): synthetic ZTF-like light curves."""
import math
import random
import unittest

import rpt_grade as G

T1 = 58600.0


def synth(f3_amp=0.0, f2_dt=300.0, seed=1, end=60500.0, extra_key=False):
    rng = random.Random(seed)
    eps = []
    offs = {"1_1_1_zg": 5.0, "2_3_4_zg": -3.0}
    t = 58200.0
    while t <= end:
        for k, off in offs.items():
            f = off + 300.0 * G.template(t, T1, 20.0, 60.0)
            if t >= T1 + 20.0:
                f += 10.0 * G.tail(t, T1, -5.0 / 3.0)
            f += 40.0 * G.template(t, T1 + f2_dt)
            if f3_amp:
                f += f3_amp * G.template(t, T1 + 2 * f2_dt)
            eps.append({"mjd": t + (0.3 if k.startswith("2") else 0.0), "filter": "zg", "key": k,
                        "flux": f + rng.gauss(0.0, 2.0), "err": 2.0})
        t += 6.0
    if extra_key:
        # a reference that only exists inside the first return window: must not be used
        for i in range(10):
            tt = T1 + 2 * f2_dt - 20.0 + 4.0 * i
            eps.append({"mjd": tt, "filter": "zg", "key": "9_9_9_zg", "flux": 500.0, "err": 2.0})
    eps.sort(key=lambda e: e["mjd"])
    return eps


class TestAlgebra(unittest.TestCase):
    def test_wls_line(self):
        X = [[1.0, x] for x in range(10)]
        y = [2.0 + 3.0 * x for x in range(10)]
        beta, inv, chi2 = G.wls(X, y, [1.0] * 10)
        self.assertAlmostEqual(beta[0], 2.0, places=9)
        self.assertAlmostEqual(beta[1], 3.0, places=9)
        self.assertAlmostEqual(chi2, 0.0, places=9)

    def test_singular(self):
        self.assertIsNone(G.invert([[1.0, 2.0], [2.0, 4.0]]))

    def test_template_peak(self):
        self.assertEqual(G.template(100.0, 100.0), 1.0)
        self.assertAlmostEqual(G.template(150.0, 100.0), math.exp(-1.0))
        self.assertAlmostEqual(G.template(80.0, 100.0), math.exp(-0.5))

    def test_tail(self):
        self.assertEqual(G.tail(T1 - 40.0, T1, -5.0 / 3.0), 0.0)
        self.assertAlmostEqual(G.tail(T1 + 70.0, T1, -5.0 / 3.0), 1.0)


class TestGrading(unittest.TestCase):
    target = {"name": "SYN", "t1": T1, "delta_expected": 300.0}

    def test_returned(self):
        r = G.grade_target(synth(f3_amp=20.0), self.target, "zg")
        self.assertTrue(r["G1_flare1"]["ok"])
        self.assertTrue(r["G2_flare2"]["ok"])
        self.assertLess(abs(r["G2_flare2"]["t2"] - (T1 + 300.0)), 4.0)
        self.assertTrue(r["G3_timing"]["ok"])
        self.assertEqual(r["outcome"], "RETURNED")
        self.assertAlmostEqual(r["windows"][0]["best_R"], 0.5, delta=0.1)

    def test_no_return(self):
        r = G.grade_target(synth(f3_amp=0.0, extra_key=True), self.target, "zg")
        self.assertIn(r["outcome"], ("NO_RETURN_TENTH", "NO_RETURN_HALF"))
        w = r["windows"][0]
        self.assertNotIn("9_9_9_zg", w["keys"])
        self.assertLess(w["max_R_upper3"], 0.5)
        self.assertGreaterEqual(r["n_windows_evaluable"], 3)
        self.assertEqual(r["n_windows_seen"], 0)
        self.assertLess(r["any_later"]["best"]["S"], 5.0)

    def test_timing_gate(self):
        r = G.grade_target(synth(f2_dt=150.0), self.target, "zg")
        self.assertTrue(r["G2_flare2"]["ok"])
        self.assertFalse(r["G3_timing"]["ok"])
        self.assertEqual(r["outcome"], "UNGRADABLE")

    def test_population(self):
        p = G.population([{"name": "a", "outcome": "NO_RETURN_HALF"},
                          {"name": "b", "outcome": "UNGRADABLE"},
                          {"name": "c", "outcome": "NO_RETURN_TENTH"}])
        self.assertEqual(p["verdict"], "NONE_RETURNED")
        self.assertEqual(p["n_graded"], 2)
        p2 = G.population([{"name": "a", "outcome": "RETURNED"}])
        self.assertEqual(p2["returned"], ["a"])

    def test_frozen_targets(self):
        names = [t["name"] for t in G.TARGETS]
        self.assertEqual(names, ["AT2019baf", "AT2019ehz", "AT2020acka", "AT2021uqv"])
        self.assertAlmostEqual(G.TARGETS[1]["t1"], 58618.69)


if __name__ == "__main__":
    unittest.main()

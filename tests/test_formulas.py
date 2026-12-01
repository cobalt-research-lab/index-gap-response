"""Unit tests of the frozen formulas against analytic cases. Run: .venv/bin/python -I -m unittest discover -s tests"""
import os
import sys
import unittest

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "src"))

from pennresp import physics, stats, controls  # noqa: E402
from pennresp.chem import anion_family, parse_formula, reduced_formula_from_counts  # noqa: E402
from pennresp.rii import extract_eps, keyword_spgs, aniso_split, comment_temperatures_K  # noqa: E402


class TestPhysics(unittest.TestCase):
    def test_plasma_energy_silicon(self):
        # Protocol §8 physics check: Si, a = 5.431 A, 8 atoms x 4 e in 160.2 A^3 -> 16.6 +/- 0.1 eV
        v = 5.431 ** 3
        self.assertAlmostEqual(v, 160.2, delta=0.1)
        self.assertLess(abs(physics.plasma_energy(32, v) - 16.6), 0.1)

    def test_plasma_constant_matches_codata(self):
        # AMENDMENTS A-26: the constant must equal hbar*sqrt(n e^2/(eps0 m_e))/e for n = 1 per Angstrom^3
        from scipy import constants as sc
        from pennresp.constants import HBAR_WP_CONST
        ref = sc.hbar * np.sqrt(1e30 * sc.e ** 2 / (sc.epsilon_0 * sc.m_e)) / sc.e
        self.assertLess(abs(HBAR_WP_CONST / ref - 1), 1e-7)

    def test_penn_law_round_trip(self):
        rng = np.random.default_rng(1)
        eps_o = 1 + rng.uniform(1, 10, 50)
        d = rng.uniform(0.05, 3, 50)
        ep = rng.uniform(3, 15, 50)
        for p in (1, 2, 3, 1.7):
            eps_m = physics.apply_penn_law(eps_o, d, ep, p)
            y = physics.response_y(eps_o, eps_m)
            u = physics.response_u(d, ep)
            np.testing.assert_allclose(y / u, p, rtol=1e-12)
            self.assertAlmostEqual(stats.ols_origin(u, y), p, places=12)

    def test_single_oscillator_limits_exact(self):
        df = controls.single_oscillator_check()
        for k, ph in zip(df["limit"], df["p_hat"]):
            self.assertLess(abs(ph - k), 1e-6)
        self.assertAlmostEqual(df["E_P"].iloc[0], df["E0"].iloc[0], places=9)

    def test_kk_and_fsum_rectangle(self):
        # eps2 = 1 on [a, b]: eps1(0)-1 = (2/pi) ln(b/a); wp^2 = (2/pi)(b^2-a^2)/2
        E = np.linspace(0, 60, 600001)
        a, b = 3.0, 9.0
        eps2 = ((E >= a) & (E <= b)).astype(float)
        self.assertAlmostEqual(physics.static_eps_minus_one(E, eps2), 2 / np.pi * np.log(b / a), places=4)
        self.assertAlmostEqual(physics.fsum_wp2(E, eps2), 2 / np.pi * (b * b - a * a) / 2, places=3)

    def test_L2_conserves_fsum_and_L1_is_scissor(self):
        E = np.linspace(0, 60, 60001)
        eps2 = physics.tauc_lorentz_eps2(E, 50.0, 7.0, 2.0, 4.0)
        d = 1.0
        # explicit shifted spectra on the grid
        e2s = np.interp(E - d, E, eps2, left=0.0)
        for k in (1, 2, 3):
            g = np.where(E > d, ((E - d) / np.where(E > 0, E, 1)) ** (k - 1), 0.0)
            explicit = physics.static_eps_minus_one(E, e2s * g)
            self.assertAlmostEqual(explicit, physics.shifted_eps_minus_one(E, eps2, d, k), places=3)
        g2 = np.where(E > d, (E - d) / np.where(E > 0, E, 1), 0.0)
        self.assertAlmostEqual(physics.fsum_wp2(E, e2s * g2), physics.fsum_wp2(E, eps2), delta=3e-3 * physics.fsum_wp2(E, eps2))  # 0.13% lost: tail shifted past the 60 eV grid end

    def test_c_factor(self):
        E = np.linspace(0, 60, 6001)
        eps2 = np.zeros_like(E)
        eps2[500] = 1.0
        self.assertAlmostEqual(physics.c_factor_first_order(E, eps2), 1.0, places=9)
        eps2 = physics.tauc_lorentz_eps2(E, 50.0, 7.0, 3.0, 3.0)
        self.assertGreaterEqual(physics.c_factor_first_order(E, eps2), 1.0)

    def test_wdd_fit_recovers_single_oscillator(self):
        E0, Ed = 8.0, 20.0
        E = np.linspace(0.5, 3.0, 20)
        n = np.sqrt(1 + Ed * E0 / (E0 ** 2 - E ** 2))
        fit = physics.wdd_fit(E, n)
        self.assertAlmostEqual(fit["eps_static"], 1 + Ed / E0, places=10)
        self.assertAlmostEqual(fit["E0"], E0, places=8)
        self.assertAlmostEqual(fit["Ed"], Ed, places=8)
        self.assertAlmostEqual(fit["r2"], 1.0, places=12)

    def test_rii_formulas(self):
        # Devore 1951 rutile n(o), formula 4; textbook n_o(589 nm) = 2.613
        n = physics.rii_formula_n(4, [5.913, 0.2441, 0, 0.0803, 1, 0, 0, 0, 1], 0.5893)
        self.assertAlmostEqual(float(n), 2.613, places=2)
        # formula 1 with C3 = 0.1 must equal formula 2 with C3 = 0.01
        lam = np.linspace(0.4, 2, 9)
        np.testing.assert_allclose(physics.rii_formula_n(1, [0.5, 1.2, 0.1], lam),
                                   physics.rii_formula_n(2, [0.5, 1.2, 0.01], lam), rtol=1e-12)
        # formula 8 (Retro) inverse of Lorentz-Lorenz
        r = 0.2
        self.assertAlmostEqual(float(physics.rii_formula_n(8, [r, 0, 0, 0], 1.0)) ** 2, (1 + 2 * r) / (1 - r), places=12)
        with self.assertRaises(ValueError):
            physics.rii_formula_n(6, [0, 0, 0], 1.0)


class TestStats(unittest.TestCase):
    def test_holm(self):
        adj = stats.holm({"a": 0.01, "b": 0.04, "c": 0.03, "d": 0.20})
        self.assertAlmostEqual(adj["a"], 0.04)
        self.assertAlmostEqual(adj["c"], 0.09)
        self.assertAlmostEqual(adj["b"], 0.09)
        self.assertAlmostEqual(adj["d"], 0.20)

    def test_robust_estimators_agree_without_outliers(self):
        rng = np.random.default_rng(2)
        u = rng.uniform(0.02, 0.4, 500)
        y = 2 * u + rng.normal(0, 0.01, 500)
        self.assertAlmostEqual(stats.huber_origin(u, y), stats.ols_origin(u, y), delta=0.01)
        self.assertAlmostEqual(stats.theil_sen_origin(u, y), 2.0, delta=0.02)

    def test_cluster_bootstrap_covers(self):
        rng = np.random.default_rng(3)
        G = 200
        cl = rng.integers(0, G, 1000)
        u = rng.uniform(0.02, 0.4, 1000)
        y = 2 * u + rng.normal(0, 0.05, G)[cl] * u + rng.normal(0, 0.01, 1000)
        b = stats.bootstrap_ols_origin(u, y, cl, 2000, rng)
        lo, hi = stats.pct_ci(b)
        self.assertTrue(lo < stats.ols_origin(u, y) < hi)

    def test_boot_p(self):
        s = np.r_[np.full(10, -1.0), np.full(990, 1.0)]
        self.assertAlmostEqual(stats.boot_p_greater(s), 11 / 1001)
        self.assertAlmostEqual(stats.boot_p_less(s), 991 / 1001)

    def test_h5_ratio_ci_resamples_p_L(self):
        # AMENDMENTS A-25: the CI of p_L/p_exp must carry p_L's uncertainty. Experimental rows follow y_exp = 1.5 u
        # exactly (p_exp is the same in every resample), so a CI that held p_L fixed would have zero width.
        import pandas as pd
        from pennresp import analysis
        rng = np.random.default_rng(11)
        n = 400
        f = [f"F{i % 150}" for i in range(n)]
        u = rng.uniform(0.02, 0.4, n)
        d = pd.DataFrame({"formula": f, "u": u, "y": 2.5 * u + rng.normal(0, 0.05, n), "is_light": True})
        e = pd.DataFrame({"formula": [f"F{i}" for i in range(20)], "eps_O": 5.0, "Eg_O": 2.0, "Eg_M": 3.0,
                          "E_P": 8.0, "Eg_V1": 3.0})
        e["u"] = np.log1p(1.0 / 8.0)
        e["y"] = 2.5 * e["u"]
        e["eps_exp"] = 1 + 4.0 * np.exp(-1.5 * e["u"])
        bands = {"L1": (0.965, 1.328), "L2": (2.03, 2.556), "L3": (3.096, 3.784)}
        pL = stats.ols_origin(d["u"], d["y"])
        out, bdf, _ = analysis.h5(d, e, pL, bands, B=300)
        lo, hi = out["ci95"]["ratio_pL_over_pexpV2"]
        self.assertAlmostEqual(out["point"]["p_exp_V2"], 1.5, places=12)
        self.assertGreater(hi - lo, 0.01)
        self.assertTrue(lo < out["point"]["ratio_pL_over_pexpV2"] < hi)


class TestChemAndRII(unittest.TestCase):
    def test_reduced_formula(self):
        self.assertEqual(reduced_formula_from_counts(parse_formula("Al4O6")), "Al2O3")
        self.assertEqual(reduced_formula_from_counts(parse_formula("Ca(OH)2")), "CaH2O2")

    def test_families(self):
        self.assertEqual(anion_family(["Al", "O"]), "oxide")
        self.assertEqual(anion_family(["Ga", "As"]), "pnictide")
        self.assertEqual(anion_family(["Na", "Cl"]), "other_halide")
        self.assertEqual(anion_family(["Li", "F"]), "fluoride")
        self.assertEqual(anion_family(["Zn", "S"]), "chalcogenide")
        self.assertEqual(anion_family(["Mg", "S", "O"]), "mixed_anion")
        self.assertEqual(anion_family(["Ti", "O"]), "other")  # literal rule: no group 1-3/12-14 cation

    def test_keywords(self):
        allowed, kws, conflict = keyword_spgs("Sapphire, corundum")
        self.assertEqual(allowed, {167})
        self.assertFalse(conflict)
        allowed, kws, conflict = keyword_spgs("rutile and anatase")
        self.assertTrue(conflict)
        allowed, kws, conflict = keyword_spgs("alpha-quartz")
        self.assertEqual(allowed, {152, 154})
        self.assertIsNone(keyword_spgs("Crystal; room temperature")[0])

    def test_aniso_and_temperature(self):
        self.assertEqual(aniso_split("Malitson-o"), ("Malitson", "uni", "o"))
        self.assertEqual(aniso_split("Querry-α")[1:], ("bi", "a"))
        self.assertEqual(aniso_split("Malitson")[1], "iso")
        self.assertAlmostEqual(comment_temperatures_K("23.3 °C. Formula")[0], 296.45)
        self.assertEqual(comment_temperatures_K("Room temperature"), [])
        self.assertAlmostEqual(comment_temperatures_K("T = 293 K")[0], 293.0)

    def test_extract_eps_formula_page(self):
        # single-oscillator Sellmeier written as formula 2: n^2-1 = Ed E0 / (E0^2 - E^2) = B lam^2/(lam^2 - C)
        E0, Ed, hc = 9.0, 15.0, 1.2398419843
        B, C = Ed / E0, (hc / E0) ** 2
        out = extract_eps(("formula", 2, [0.0, B, C], (0.2, 5.0)), E_ref=8.0)
        self.assertEqual(out["status"], "ok")
        self.assertAlmostEqual(out["eps_static"], 1 + Ed / E0, places=8)
        self.assertEqual(extract_eps(("formula", 2, [0.0, B, C], (0.2, 5.0)), E_ref=1.2)["status"], "window_too_narrow")


if __name__ == "__main__":
    unittest.main()

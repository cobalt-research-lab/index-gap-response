"""Positive controls PC1 (statistical recovery) and PC2 (physical calibration), protocol §8. All SYNTHETIC."""
import numpy as np
import pandas as pd

from . import physics
from .stats import ols_origin, pct_ci


def pc1_replicate(p_true, rng, n=861, n_clusters=300, n_boot=500):
    """One synthetic data set + estimate + cluster-bootstrap percentile CI. Returns (p_hat, lo, hi)."""
    # E_g,O ~ LogNormal(ln 3 eV, 0.5) truncated to [0.1, 12] (redraw out-of-range values)
    eg = rng.lognormal(np.log(3.0), 0.5, n)
    bad = (eg < 0.1) | (eg > 12)
    while bad.any():
        eg[bad] = rng.lognormal(np.log(3.0), 0.5, bad.sum())
        bad = (eg < 0.1) | (eg > 12)
    wp = rng.uniform(14, 30, n)
    ep = eg * (1 + rng.gamma(2.0, 0.6, n))
    eps_o = 1 + (wp / ep) ** 2
    delta = rng.uniform(0.05, 3.0, n) * (0.3 + 0.7 * rng.beta(2, 2, n))
    eps_m = physics.apply_penn_law(eps_o, delta, ep, p_true)
    # clusters of random size: each entry assigned to one of n_clusters formulas with Dirichlet(1) weights
    w = rng.dirichlet(np.ones(n_clusters))
    cl = rng.choice(n_clusters, n, p=w)
    # measurement noise: ln-normal sigma 0.02 on eps-1 at each level
    eps_o_n = 1 + (eps_o - 1) * np.exp(rng.normal(0, 0.02, n))
    eps_m_n = 1 + (eps_m - 1) * np.exp(rng.normal(0, 0.02, n))
    # valence-count error: multiplicative LogNormal(0, 0.10) on hbar*w_p, shared within a formula cluster
    vc = np.exp(rng.normal(0, 0.10, n_clusters))[cl]
    ep_est = physics.penn_gap(wp * vc, eps_o_n)
    u = physics.response_u(delta, ep_est)
    y = physics.response_y(eps_o_n, eps_m_n)
    p_hat = ols_origin(u, y)
    G = n_clusters
    suy = np.bincount(cl, weights=u * y, minlength=G)
    suu = np.bincount(cl, weights=u * u, minlength=G)
    present = np.flatnonzero(np.bincount(cl, minlength=G) > 0)
    suy, suu = suy[present], suu[present]
    Gp = len(present)
    cnt = rng.multinomial(Gp, np.full(Gp, 1.0 / Gp), size=n_boot)
    boot = (cnt @ suy) / (cnt @ suu)
    lo, hi = pct_ci(boot)
    return p_hat, lo, hi


def pc1(rng, replicates=500, **kw):
    rows = []
    for p in (1, 2, 3):
        for r in range(replicates):
            ph, lo, hi = pc1_replicate(p, rng, **kw)
            rows.append({"label": "SYNTHETIC", "p_true": p, "rep": r, "p_hat": ph, "ci_lo": lo, "ci_hi": hi,
                         "covered": lo <= p <= hi})
    return pd.DataFrame(rows)


def pc2_spectrum(rng, E):
    K = int(rng.integers(1, 7))
    Et = rng.uniform(1, 9)
    eps2 = np.zeros_like(E)
    params = []
    for _ in range(K):
        E0 = Et + rng.uniform(0.5, 8)
        C = rng.uniform(0.3, 4)
        A = rng.uniform(0.0, 1.0) * 100 + 1e-6  # random positive amplitude
        eps2 += physics.tauc_lorentz_eps2(E, A, E0, C, Et)
        params.append((A, E0, C))
    return eps2, Et, K


def pc2(rng, n_spectra=2000, grid_max=60.0, grid_points=6000, deltas=(0.3, 1.0, 2.0)):
    E = np.linspace(0.0, grid_max, grid_points)
    rows = []
    for s in range(n_spectra):
        eps2, Et, K = pc2_spectrum(rng, E)
        em1 = physics.static_eps_minus_one(E, eps2)
        wp = np.sqrt(physics.fsum_wp2(E, eps2))
        ep = wp / np.sqrt(em1)
        c1 = physics.c_factor_first_order(E, eps2)
        for d in deltas:
            u = np.log1p(d / ep)
            for k in (1, 2, 3):
                em1p = physics.shifted_eps_minus_one(E, eps2, d, k)
                y = np.log(em1 / em1p)
                rows.append({"label": "SYNTHETIC", "spectrum": s, "K": K, "E_t": Et, "eps_static": 1 + em1,
                             "hbar_wp": wp, "E_P": ep, "Delta": d, "limit": k, "y": y, "u": u,
                             "c": (y / u) / k, "c_first_order": c1})
    return pd.DataFrame(rows)


def single_oscillator_check(E0=5.0, deltas=(0.3, 1.0, 2.0)):
    """Analytic check: a single sharp oscillator must give p_hat = 1, 2, 3 exactly."""
    E = np.linspace(0.0, 60.0, 6001)
    eps2 = np.zeros_like(E)
    i = int(np.argmin(np.abs(E - E0)))
    eps2[i] = 1.0
    E0g = E[i]
    em1 = physics.static_eps_minus_one(E, eps2)
    wp = np.sqrt(physics.fsum_wp2(E, eps2))
    ep = wp / np.sqrt(em1)
    out = []
    for k in (1, 2, 3):
        ys, us = [], []
        for d in deltas:
            ys.append(np.log(em1 / physics.shifted_eps_minus_one(E, eps2, d, k)))
            us.append(np.log1p(d / ep))
        out.append({"limit": k, "p_hat": ols_origin(np.array(us), np.array(ys)), "E_P": ep, "E0": E0g})
    return pd.DataFrame(out)


def calibrate_bands(c_values):
    c10, c90 = np.quantile(c_values, [0.10, 0.90])
    bands = {f"L{k}": (k * c10 - 0.1, k * c90 + 0.1) for k in (1, 2, 3)}
    overlaps = []
    keys = ["L1", "L2", "L3"]
    for i in range(3):
        for j in range(i + 1, 3):
            a, b = bands[keys[i]], bands[keys[j]]
            lo, hi = max(a[0], b[0]), min(a[1], b[1])
            if lo <= hi:
                overlaps.append({"bands": f"{keys[i]}&{keys[j]}", "region": (lo, hi)})
    return {"c10": float(c10), "c90": float(c90), "bands": {k: [float(v[0]), float(v[1])] for k, v in bands.items()},
            "non_discriminating_overlaps": [{"bands": o["bands"], "region": [float(o["region"][0]),
                                                                              float(o["region"][1])]}
                                            for o in overlaps],
            "fallback_ratio_test": bool(c90 > 1.5)}

"""Estimators and resampling procedures of the SAP (frozen v1.0)."""
import zlib

import numpy as np
from scipy import stats as sps

from .constants import SEED


def rng_for(name: str, seed: int = SEED):
    """Deterministic, analysis-specific generator: default_rng([SEED, crc32(name)])."""
    return np.random.default_rng([seed, zlib.crc32(name.encode())])


def ols_origin(u, y):
    u = np.asarray(u, float)
    y = np.asarray(y, float)
    return float(np.sum(u * y) / np.sum(u * u))


def ols_origin_r2_uncentred(u, y):
    p = ols_origin(u, y)
    return 1.0 - float(np.sum((y - p * u) ** 2) / np.sum(y * y))


def ols_intercept(x, y):
    """Returns (intercept, slope, residuals)."""
    x = np.asarray(x, float)
    y = np.asarray(y, float)
    X = np.column_stack([np.ones_like(x), x])
    coef, *_ = np.linalg.lstsq(X, y, rcond=None)
    return float(coef[0]), float(coef[1]), y - X @ coef


def ols_origin_cov(u, z, y):
    """Through-origin OLS of y on [u, z]; returns (p, gamma)."""
    X = np.column_stack([u, z])
    coef, *_ = np.linalg.lstsq(X, y, rcond=None)
    return float(coef[0]), float(coef[1])


def theil_sen_origin(u, y, umin=0.02):
    """Theil-Sen-through-origin companion of SAP §2: median_i(y_i/u_i) for u_i >= umin."""
    u = np.asarray(u, float)
    y = np.asarray(y, float)
    m = u >= umin
    return float(np.median(y[m] / u[m]))


def huber_origin(u, y, k=1.345, tol=1e-10, maxit=200):
    """Huber M-estimate of the through-origin slope (IRLS, scale = MAD/0.6745 re-estimated each step)."""
    u = np.asarray(u, float)
    y = np.asarray(y, float)
    p = ols_origin(u, y)
    for _ in range(maxit):
        r = y - p * u
        s = np.median(np.abs(r - np.median(r))) / 0.6745
        if s <= 0:
            break
        a = np.abs(r / s)
        w = np.where(a <= k, 1.0, k / np.maximum(a, 1e-300))
        p_new = float(np.sum(w * u * y) / np.sum(w * u * u))
        if abs(p_new - p) < tol:
            p = p_new
            break
        p = p_new
    return p


def cooks_distance_origin(u, y):
    u = np.asarray(u, float)
    y = np.asarray(y, float)
    p = ols_origin(u, y)
    r = y - p * u
    n = len(u)
    s2 = np.sum(r ** 2) / (n - 1)
    h = u ** 2 / np.sum(u ** 2)
    return r ** 2 / (1 * s2) * h / (1 - h) ** 2


def spearman(a, b):
    return float(sps.spearmanr(a, b).statistic)


class ClusterIndex:
    """Members of each cluster (e.g. reduced formula) for fast cluster-bootstrap index construction."""

    def __init__(self, clusters):
        clusters = np.asarray(clusters)
        self.labels, inv = np.unique(clusters, return_inverse=True)
        order = np.argsort(inv, kind="stable")
        counts = np.bincount(inv, minlength=len(self.labels))
        self.members = np.split(order, np.cumsum(counts)[:-1])
        self.inv = inv
        self.G = len(self.labels)

    def draw(self, rng, return_picks=False):
        pick = rng.integers(0, self.G, self.G)
        idx = np.concatenate([self.members[g] for g in pick])
        return (idx, pick) if return_picks else idx

    def counts(self, rng, B):
        """B x G matrix of multinomial cluster counts (resampling G clusters with replacement)."""
        return rng.multinomial(self.G, np.full(self.G, 1.0 / self.G), size=B)


def bootstrap_ols_origin(u, y, clusters, B, rng):
    """Fast cluster bootstrap of the through-origin slope using per-cluster sums."""
    ci = ClusterIndex(clusters)
    suy = np.bincount(ci.inv, weights=np.asarray(u) * np.asarray(y), minlength=ci.G)
    suu = np.bincount(ci.inv, weights=np.asarray(u) ** 2, minlength=ci.G)
    cnt = ci.counts(rng, B)
    return (cnt @ suy) / (cnt @ suu)


def bootstrap_generic(n_items_clusters, stat_fn, B, rng):
    """Generic cluster bootstrap: stat_fn(index_array) -> float or 1-D array; returns B x k array."""
    ci = ClusterIndex(n_items_clusters)
    out = []
    for _ in range(B):
        out.append(np.atleast_1d(stat_fn(ci.draw(rng))))
    return np.vstack(out)


def pct_ci(samples, level=0.95):
    s = np.asarray(samples, float)
    s = s[np.isfinite(s)]
    a = (1 - level) / 2
    return float(np.quantile(s, a)), float(np.quantile(s, 1 - a))


def boot_p_two_sided(samples, null=0.0):
    s = np.asarray(samples, float)
    s = s[np.isfinite(s)]
    B = len(s)
    lo = (1 + np.sum(s <= null)) / (B + 1)
    hi = (1 + np.sum(s >= null)) / (B + 1)
    return float(min(1.0, 2 * min(lo, hi)))


def boot_p_greater(samples, null=0.0):
    """One-sided bootstrap p for H_a: theta > null (share of resamples <= null)."""
    s = np.asarray(samples, float)
    s = s[np.isfinite(s)]
    return float((1 + np.sum(s <= null)) / (len(s) + 1))


def boot_p_less(samples, null=0.0):
    s = np.asarray(samples, float)
    s = s[np.isfinite(s)]
    return float((1 + np.sum(s >= null)) / (len(s) + 1))


def holm(pvals: dict):
    """Holm-Bonferroni step-down adjusted p-values."""
    items = sorted(pvals.items(), key=lambda kv: kv[1])
    m = len(items)
    adj = {}
    running = 0.0
    for i, (k, p) in enumerate(items):
        running = max(running, min(1.0, (m - i) * p))
        adj[k] = running
    return adj

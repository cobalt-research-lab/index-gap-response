"""Physics formulas of MATHEMATICAL_FORMULATION.md (frozen v1.0). Pure functions; unit-tested in tests/."""
import numpy as np

from .constants import HBAR_WP_CONST, HC_EV_UM


def plasma_energy(n_valence, volume_A3):
    """Valence plasma energy hbar*omega_p in eV from electrons per cell and cell volume (Angstrom^3)."""
    return HBAR_WP_CONST * np.sqrt(np.asarray(n_valence, float) / np.asarray(volume_A3, float))


def penn_gap(hbar_wp, eps):
    """Penn gap E_P = hbar*omega_p / sqrt(eps - 1) (eV)."""
    return np.asarray(hbar_wp, float) / np.sqrt(np.asarray(eps, float) - 1.0)


def response_u(delta, e_p):
    """u = ln(1 + Delta/E_P)."""
    return np.log1p(np.asarray(delta, float) / np.asarray(e_p, float))


def response_y(eps_o, eps_m):
    """y = ln[(eps_O - 1)/(eps_M - 1)]."""
    return np.log((np.asarray(eps_o, float) - 1.0) / (np.asarray(eps_m, float) - 1.0))


def apply_penn_law(eps_o, delta, e_p, p):
    """Eq. (1) solved for the shifted permittivity: eps' - 1 = (eps_O - 1) (1 + Delta/E_P)^(-p)."""
    return 1.0 + (np.asarray(eps_o, float) - 1.0) * (1.0 + np.asarray(delta, float) / np.asarray(e_p, float)) ** (-p)


# ---------------------------------------------------------------- spectra (PC2)
def tauc_lorentz_eps2(E, A, E0, C, Eg):
    """Tauc-Lorentz eps2(E) (Jellison & Modine form); zero below Eg."""
    E = np.asarray(E, float)
    out = np.zeros_like(E)
    m = E > Eg
    Em = E[m]
    out[m] = (A * E0 * C * (Em - Eg) ** 2) / ((Em ** 2 - E0 ** 2) ** 2 + C ** 2 * Em ** 2) / Em
    return out


def _trapz(y, x):
    return float(np.sum(0.5 * (y[1:] + y[:-1]) * np.diff(x)))


def static_eps_minus_one(E, eps2):
    """eps1(0) - 1 = (2/pi) * int eps2(w)/w dw (Kramers-Kronig at w=0). Points at E=0 must have eps2=0."""
    E = np.asarray(E, float)
    integrand = np.where(E > 0, eps2 / np.where(E > 0, E, 1.0), 0.0)
    return 2.0 / np.pi * _trapz(integrand, E)


def fsum_wp2(E, eps2):
    """Spectral f-sum: (hbar w_p)^2 = (2/pi) * int w eps2(w) dw (eV^2)."""
    return 2.0 / np.pi * _trapz(np.asarray(E, float) * eps2, np.asarray(E, float))


def shifted_eps_minus_one(E, eps2, delta, limit):
    """eps1'(0) - 1 after the exact limit-k transformation eps2'(w) = eps2(w - Delta) g_k(w).

    Uses the substitution E = w - Delta, so no interpolation is needed:
      L1: (2/pi) int eps2(E)/(E+D) dE ; L2: (2/pi) int eps2(E) E/(E+D)^2 dE ; L3: (2/pi) int eps2(E) E^2/(E+D)^3 dE
    """
    E = np.asarray(E, float)
    k = int(limit)
    integrand = eps2 * E ** (k - 1) / (E + delta) ** k
    return 2.0 / np.pi * _trapz(integrand, E)


def c_factor_first_order(E, eps2):
    """c = <1/E>_w * <E^2>_w^(1/2) with weight w ~ eps2/E (MATHEMATICAL_FORMULATION §2.1)."""
    E = np.asarray(E, float)
    w = np.where(E > 0, eps2 / np.where(E > 0, E, 1.0), 0.0)
    norm = _trapz(w, E)
    inv = _trapz(np.where(E > 0, w / np.where(E > 0, E, 1.0), 0.0), E) / norm
    sq = _trapz(w * E ** 2, E) / norm
    return inv * np.sqrt(sq)


# ---------------------------------------------------------------- refractiveindex.info dispersion formulas
def rii_formula_n(ftype, coeffs, lam_um):
    """Refractive index n(lambda) for refractiveindex.info formula types 1-9 (database/doc/Dispersion formulas.pdf).

    Type 6 (gases) raises ValueError: excluded by protocol §6.4.
    """
    c = list(coeffs) + [0.0] * (17 - len(coeffs))
    lam = np.asarray(lam_um, float)
    l2 = lam ** 2
    if ftype == 1:
        s = c[0] + sum(c[i] * l2 / (l2 - c[i + 1] ** 2) for i in range(1, 17, 2) if c[i] != 0)
        return np.sqrt(1.0 + s)
    if ftype == 2:
        s = c[0] + sum(c[i] * l2 / (l2 - c[i + 1]) for i in range(1, 17, 2) if c[i] != 0)
        return np.sqrt(1.0 + s)
    if ftype == 3:
        s = c[0] + sum(c[i] * lam ** c[i + 1] for i in range(1, 17, 2) if c[i] != 0)
        return np.sqrt(s)
    if ftype == 4:
        s = c[0]
        if c[1] != 0:
            s = s + c[1] * lam ** c[2] / (l2 - c[3] ** c[4])
        if c[5] != 0:
            s = s + c[5] * lam ** c[6] / (l2 - c[7] ** c[8])
        s = s + sum(c[i] * lam ** c[i + 1] for i in range(9, 17, 2) if c[i] != 0)
        return np.sqrt(s)
    if ftype == 5:
        return c[0] + sum(c[i] * lam ** c[i + 1] for i in range(1, 11, 2) if c[i] != 0)
    if ftype == 6:
        raise ValueError("formula 6 (gases) excluded")
    if ftype == 7:
        L = 1.0 / (l2 - 0.028)
        return c[0] + c[1] * L + c[2] * L ** 2 + c[3] * l2 + c[4] * l2 ** 2 + c[5] * l2 ** 3
    if ftype == 8:
        r = c[0] + c[1] * l2 / (l2 - c[2]) + c[3] * l2
        return np.sqrt((1.0 + 2.0 * r) / (1.0 - r))
    if ftype == 9:
        s = c[0] + c[1] / (l2 - c[2]) + c[3] * (lam - c[4]) / ((lam - c[4]) ** 2 + c[5])
        return np.sqrt(s)
    raise ValueError(f"unknown formula type {ftype}")


def energy_to_um(E_eV):
    return HC_EV_UM / np.asarray(E_eV, float)


def wdd_fit(E, n):
    """WDD linearisation 1/(n^2-1) = a - b E^2 by least squares (MATHEMATICAL_FORMULATION §7).

    Returns dict(a, b, r2, eps_static=1+1/a, E0=sqrt(a/b), Ed=1/sqrt(a b)) (E0, Ed NaN if b<=0).
    """
    E = np.asarray(E, float)
    yv = 1.0 / (np.asarray(n, float) ** 2 - 1.0)
    X = np.column_stack([np.ones_like(E), -E ** 2])
    coef, *_ = np.linalg.lstsq(X, yv, rcond=None)
    a, b = coef
    pred = X @ coef
    ss_res = float(np.sum((yv - pred) ** 2))
    ss_tot = float(np.sum((yv - yv.mean()) ** 2))
    r2 = 1.0 - ss_res / ss_tot if ss_tot > 0 else (1.0 if ss_res < 1e-30 else 0.0)
    E0 = np.sqrt(a / b) if (b > 0 and a > 0) else np.nan
    Ed = 1.0 / np.sqrt(a * b) if (b > 0 and a > 0) else np.nan
    return {"a": float(a), "b": float(b), "r2": float(r2), "eps_static": float(1.0 + 1.0 / a) if a > 0 else np.nan,
            "E0": float(E0), "Ed": float(Ed)}

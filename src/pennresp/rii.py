"""refractiveindex.info experimental arm (protocol §6, MATHEMATICAL_FORMULATION §7).

Reads YAML pages directly from the verified tarball (no extraction to disk)."""
import re
import tarfile

import numpy as np
import pandas as pd
import yaml

from . import physics
from .chem import parse_formula, reduced_formula_from_counts
from .constants import HC_EV_UM, POLYMORPH_KEYWORDS, RII_BAD_DIVIDER, RII_BAD_PAGE

ANISO = {"-o": ("uni", "o"), "-e": ("uni", "e"),
         "-alpha": ("bi", "a"), "-beta": ("bi", "b"), "-gamma": ("bi", "c"),
         "-α": ("bi", "a"), "-β": ("bi", "b"), "-γ": ("bi", "c"),
         "-x": ("bi", "a"), "-y": ("bi", "b"), "-z": ("bi", "c")}


class RIITar:
    def __init__(self, path):
        self.tf = tarfile.open(path, "r:gz")
        self.names = {}
        for m in self.tf.getmembers():
            if m.isfile():
                key = m.name.split("/database/", 1)[-1] if "/database/" in m.name else m.name
                self.names[key] = m

    def read(self, rel):
        m = self.names.get(rel)
        if m is None:
            return None
        return self.tf.extractfile(m).read().decode("utf-8")


def catalog_pages(cat_text):
    """Yield dicts for every PAGE of shelf 'main' with its book, book name, current divider, page name, data path."""
    main = cat_text.split("- SHELF: organic")[0]
    out = []
    book = bname = None
    div = ""
    lines = main.splitlines()
    i = 0
    while i < len(lines):
        line = lines[i]
        m = re.match(r"\s+- BOOK: (.+?)\s*$", line)
        if m:
            book = m.group(1)
            div = ""
            nm = re.match(r"\s+name: \"(.*)\"", lines[i + 1]) if i + 1 < len(lines) else None
            bname = nm.group(1) if nm else book
            i += 1
            continue
        m = re.match(r"\s+- DIVIDER: \"(.*)\"", line)
        if m and book is not None and line.startswith("        "):
            div = m.group(1)
            i += 1
            continue
        m = re.match(r"\s+- PAGE: (.+?)\s*$", line)
        if m and book:
            page = m.group(1)
            pname = dpath = ""
            for j in range(i + 1, min(i + 4, len(lines))):
                mm = re.match(r"\s+name: \"(.*)\"", lines[j])
                if mm:
                    pname = mm.group(1)
                mm = re.match(r"\s+data: (.+?)\s*$", lines[j])
                if mm:
                    dpath = mm.group(1)
            out.append({"book": book, "book_name": bname, "divider": div, "page": page, "page_name": pname,
                        "data": dpath})
        i += 1
    return out


TEMP_RE = re.compile(r"(-?\d+(?:\.\d+)?)\s*(?:°\s*C|ºC|deg\s*C|K\b)")


def comment_temperatures_K(text):
    temps = []
    for m in TEMP_RE.finditer(text or ""):
        v = float(m.group(1))
        unit = m.group(0)[len(m.group(1)):].strip()
        temps.append(v if unit.startswith("K") else v + 273.15)
    return temps


def book_formula(book):
    try:
        return reduced_formula_from_counts(parse_formula(book.split("-")[0]))
    except Exception:
        return None


def keyword_spgs(text):
    """Return (set of allowed spg or None, keywords found, conflict flag)."""
    t = text.lower()
    found = []
    for kw, spgs in POLYMORPH_KEYWORDS:
        if kw in t:
            found.append((kw, spgs))
    # nested keywords: 'quartz' inside 'α-quartz', 'diamond' inside '... diamond' are the same constraint
    constraints = [s for _, s in found if s is not None]
    if not constraints:
        return None, [k for k, _ in found], False
    allowed = set.intersection(*[set(s) for s in constraints])
    return (allowed if allowed else set()), [k for k, _ in found], not allowed


def page_n_source(doc):
    """Return ('formula', type, coeffs, (lmin,lmax)) or ('table', lam, n) from a page YAML dict."""
    for blk in doc.get("DATA", []) or []:
        t = str(blk.get("type", ""))
        if t.startswith("formula"):
            ft = int(t.split()[1])
            co = [float(x) for x in str(blk.get("coefficients", "")).split()]
            rng = [float(x) for x in str(blk.get("wavelength_range", blk.get("range", ""))).split()]
            return ("formula", ft, co, (rng[0], rng[1]))
        if t in ("tabulated nk", "tabulated n"):
            arr = np.array([[float(v) for v in ln.split()] for ln in str(blk["data"]).strip().splitlines()
                            if ln.strip()])
            return ("table", arr[:, 0], arr[:, 1])
    return None


def extract_eps(src, E_ref, n_grid=20, e_lo_floor=0.5):
    """WDD extrapolation of one page. Returns dict with status and eps_static."""
    if src is None:
        return {"status": "no_n_data"}
    if src[0] == "formula":
        _, ft, co, (lmin, lmax) = src
        if ft == 6:
            return {"status": "formula6_gas"}
        Emin_page, Emax_page = HC_EV_UM / lmax, HC_EV_UM / lmin
    else:
        lam = src[1]
        Emin_page, Emax_page = HC_EV_UM / lam.max(), HC_EV_UM / lam.min()
    E_lo = max(e_lo_floor, Emin_page)  # 0.5 eV frozen; other values only in labelled exploratory runs
    E_hi = min(0.6 * E_ref, 3.1, Emax_page)
    if E_hi - E_lo < 0.4:
        return {"status": "window_too_narrow", "E_lo": E_lo, "E_hi": E_hi}
    E = np.linspace(E_lo, E_hi, n_grid)
    if src[0] == "formula":
        with np.errstate(invalid="ignore", divide="ignore"):
            n = physics.rii_formula_n(ft, co, HC_EV_UM / E)
    else:
        Et = HC_EV_UM / src[1]
        nt = src[2]
        inwin = (Et >= E_lo - 1e-12) & (Et <= E_hi + 1e-12)
        if inwin.sum() < 5:
            return {"status": "table_lt5_points", "E_lo": E_lo, "E_hi": E_hi}
        o = np.argsort(Et)
        n = np.interp(E, Et[o], nt[o])
    if not np.all(np.isfinite(n)) or np.any(n <= 1):
        return {"status": "invalid_n", "E_lo": E_lo, "E_hi": E_hi}
    fit = physics.wdd_fit(E, n)
    st = "ok"
    if fit["b"] <= 0:
        st = "reject_b_le_0"
    elif fit["r2"] < 0.98:
        st = "reject_r2"
    elif not np.isfinite(fit["eps_static"]):
        st = "reject_a_le_0"
    return {"status": st, "E_lo": E_lo, "E_hi": E_hi, "n_lo": float(n[0]), "n_hi": float(n[-1]), **fit}


def aniso_split(page, v11=False):
    """v1.0 (literal): anisotropy only from a terminal suffix. v1.1 (AMENDMENTS A-20): also a suffix followed by one
    trailing condition tag such as '-20C' or '-300K' (e.g. 'Shi-o-20C' pairs with 'Shi-e-20C')."""
    for suf, (kind, comp) in ANISO.items():
        if page.endswith(suf):
            return page[: -len(suf)], kind, comp
    if v11:
        m = re.match(r"^(.*)(-o|-e|-alpha|-beta|-gamma|-α|-β|-γ|-x|-y|-z)(-[0-9.]+[CK])$", page)
        if m:
            kind, comp = ANISO[m.group(2)]
            return m.group(1) + m.group(3), kind, comp
    return page, "iso", None

"""Experimental matching (protocol §6) and Matbench gaps. Produces per-page and per-material tables."""
import gzip
import json

import numpy as np
import pandas as pd
import yaml

from .chem import parse_formula, reduced_formula_from_counts
from .constants import RII_BAD_DIVIDER, RII_BAD_PAGE
from .rii import (RIITar, aniso_split, book_formula, catalog_pages, comment_temperatures_K, extract_eps,
                  keyword_spgs, page_n_source)


def page_table(rii_tar_path, v11=False):
    tar = RIITar(rii_tar_path)
    cat = tar.read("catalog-nk.yml")
    pages = catalog_pages(cat)
    rows = []
    for p in pages:
        r = dict(p)
        r["formula"] = book_formula(p["book"])
        dv = p["divider"].lower()
        r["excl_divider"] = any(t in dv for t in RII_BAD_DIVIDER)
        txt = tar.read("data/" + p["data"]) if p["data"] else None
        doc = {}
        if txt is not None:
            try:
                doc = yaml.safe_load(txt) or {}
            except yaml.YAMLError:
                doc = {}
        comments = str(doc.get("COMMENTS", "") or "")
        r["comments"] = comments.strip().replace("\n", " ")[:300]
        pg = (p["page"] + " " + p["page_name"]).lower()
        r["excl_page_text"] = any(t in pg or t in comments.lower() for t in RII_BAD_PAGE)
        temps = comment_temperatures_K(comments)
        cond = doc.get("CONDITIONS") or {}
        if isinstance(cond, dict) and cond.get("temperature") is not None:
            try:
                temps.append(float(cond["temperature"]))
            except (TypeError, ValueError):
                pass
        r["temps_K"] = ";".join(f"{t:.1f}" for t in temps)
        r["excl_temperature"] = bool(temps) and not all(283 <= t <= 303 for t in temps)
        if p["book"] == "C":
            r["excl_carbon_not_diamond"] = "diamond" not in (p["divider"] + " " + p["page_name"]).lower()
        else:
            r["excl_carbon_not_diamond"] = False
        r["excl_no_formula"] = r["formula"] is None
        src = page_n_source(doc) if doc else None
        r["n_source"] = src[0] if src else "none"
        r["formula_type"] = src[1] if src and src[0] == "formula" else np.nan
        r["_src"] = src
        # v1.1 integrity checks (AMENDMENTS A-18, A-19); recorded for v1.0 too but applied only when v11=True
        parts = p["data"].split("/")
        folder_formula = book_formula(parts[1]) if len(parts) > 2 and parts[0] == "main" else None
        r["flag_data_path_mismatch"] = (folder_formula is None) or (folder_formula != r["formula"])
        r["flag_computed_divider"] = any(t in dv for t in ("ab initio", "calculation"))
        base, kind, comp = aniso_split(p["page"], v11=v11)
        r["aniso_base"], r["aniso_kind"], r["aniso_comp"] = base, kind, comp
        kwtext = " ".join([p["book_name"], p["page"], p["page_name"], p["divider"], comments])
        allowed, kws, conflict = keyword_spgs(kwtext)
        r["keywords"] = ";".join(kws)
        r["kw_allowed_spg"] = "" if allowed is None else ";".join(str(s) for s in sorted(allowed))
        r["kw_conflict"] = conflict
        rows.append(r)
    return pd.DataFrame(rows)


def match_and_extract(pages, P_all, v11=False, spg_override=None, e_lo_floor=0.5):
    """spg_override / e_lo_floor: only for labelled post-hoc exploratory analyses (AMENDMENTS A-22, A-23)."""
    """Assign each eligible page to a P_all entry, run WDD extraction, combine anisotropic pages, aggregate."""
    pa = P_all.set_index("jid")
    by_formula = {f: g for f, g in P_all.groupby("formula")}
    elig = pages[~(pages["excl_divider"] | pages["excl_page_text"] | pages["excl_temperature"]
                   | pages["excl_carbon_not_diamond"] | pages["excl_no_formula"])].copy()
    if v11:
        elig = elig[~(elig["flag_data_path_mismatch"] | elig["flag_computed_divider"])].copy()
    recs = []
    for i, r in elig.iterrows():
        rec = {"row": i, "book": r["book"], "page": r["page"], "formula": r["formula"], "keywords": r["keywords"]}
        cands = by_formula.get(r["formula"])
        if cands is None:
            rec["match_status"] = "formula_not_in_P_all"
            recs.append(rec)
            continue
        if r["kw_conflict"]:
            rec["match_status"] = "keyword_conflict"
            recs.append(rec)
            continue
        if spg_override and r["formula"] in spg_override:
            cands = cands[cands["spg"].isin(spg_override[r["formula"]])]
            if len(cands) == 0:
                rec["match_status"] = "override_spg_not_in_P_all"
                recs.append(rec)
                continue
            rec["match_rule"] = "override_post_hoc"
        elif r["kw_allowed_spg"]:
            allowed = {int(s) for s in r["kw_allowed_spg"].split(";")}
            cands = cands[cands["spg"].isin(allowed)]
            if len(cands) == 0:
                rec["match_status"] = "keyword_spg_not_in_P_all"
                recs.append(rec)
                continue
            rec["match_rule"] = "keyword"
        else:
            rec["match_rule"] = "lowest_formation_energy"
        best = cands.sort_values("E_form").iloc[0]
        rec["jid"] = best["jid"]
        rec["spg"] = int(best["spg"])
        ex = extract_eps(r["_src"], E_ref=float(best["Eg_M"]), e_lo_floor=e_lo_floor)
        rec["match_status"] = "matched"
        rec["extract_status"] = ex["status"]
        for k in ("E_lo", "E_hi", "a", "b", "r2", "eps_static", "E0", "Ed", "n_lo", "n_hi"):
            rec[k] = ex.get(k, np.nan)
        rec["aniso_base"], rec["aniso_kind"], rec["aniso_comp"] = r["aniso_base"], r["aniso_kind"], r["aniso_comp"]
        recs.append(rec)
    pr = pd.DataFrame(recs)
    # combine anisotropic pages
    units = []
    ok = pr[(pr["match_status"] == "matched")]
    for (book, base, jid), g in ok.groupby(["book", "aniso_base", "jid"], dropna=False):
        kinds = set(g["aniso_kind"])
        if kinds == {"iso"}:
            for _, r in g.iterrows():
                units.append({"book": book, "unit": r["page"], "jid": jid, "kind": "iso",
                              "status": r["extract_status"], "eps": r["eps_static"] if r["extract_status"] == "ok"
                              else np.nan, "pages": r["page"]})
            continue
        comps = {r["aniso_comp"]: r for _, r in g.iterrows() if r["aniso_kind"] != "iso"}
        for _, r in g[g["aniso_kind"] == "iso"].iterrows():
            units.append({"book": book, "unit": r["page"], "jid": jid, "kind": "iso", "status": r["extract_status"],
                          "eps": r["eps_static"] if r["extract_status"] == "ok" else np.nan, "pages": r["page"]})
        if kinds - {"iso"} == {"uni"}:
            need = {"o", "e"}
            kind = "uni"
        else:
            need = {"a", "b", "c"}
            kind = "bi"
        if set(comps) != need:
            units.append({"book": book, "unit": base, "jid": jid, "kind": kind, "status": "unpaired_anisotropic",
                          "eps": np.nan, "pages": ";".join(sorted(g["page"]))})
            continue
        sts = [comps[c]["extract_status"] for c in need]
        if not all(s == "ok" for s in sts):
            units.append({"book": book, "unit": base, "jid": jid, "kind": kind,
                          "status": "component_failed:" + ",".join(sorted(set(s for s in sts if s != "ok"))),
                          "eps": np.nan, "pages": ";".join(sorted(g["page"]))})
            continue
        if kind == "uni":
            eps = (2 * comps["o"]["eps_static"] + comps["e"]["eps_static"]) / 3
        else:
            eps = np.mean([comps[c]["eps_static"] for c in need])
        units.append({"book": book, "unit": base, "jid": jid, "kind": kind, "status": "ok", "eps": eps,
                      "pages": ";".join(sorted(g["page"]))})
    un = pd.DataFrame(units)
    good = un[un["status"] == "ok"]
    mats = []
    for jid, g in good.groupby("jid"):
        row = pa.loc[jid]
        mats.append({"jid": jid, "formula": row["formula"], "spg": int(row["spg"]), "n_units": len(g),
                     "pages_used": " | ".join(f"{b}/{p}" for b, p in zip(g["book"], g["pages"])),
                     "eps_exp": float(np.median(g["eps"])), "eps_exp_spread": float(g["eps"].max() - g["eps"].min())})
    mats = pd.DataFrame(mats)
    return pr, un, mats


def matbench_gaps(path):
    d = json.load(gzip.open(path))
    rows = []
    for comp, g in d["data"]:
        try:
            rows.append({"formula": reduced_formula_from_counts(parse_formula(comp)), "Eg_expt": float(g)})
        except Exception:
            pass
    df = pd.DataFrame(rows)
    agg = df.groupby("formula")["Eg_expt"].agg(["median", "count"]).reset_index()
    return agg.rename(columns={"median": "Eg_V1", "count": "n_matbench_rows"})

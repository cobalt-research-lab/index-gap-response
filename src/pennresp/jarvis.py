"""JARVIS-DFT 3D -> per-entry analysis table and inclusion flow (protocol §2-4)."""
import json
import zipfile

import numpy as np
import pandas as pd

from . import physics
from .chem import anion_family, reduced_formula_from_elements
from .constants import (FBLOCK, FILLED_D, LIGHT, NOBLE, TM_GROUPS_3_10, VALENCE_A, VALENCE_B, crystal_system)


def _f(v):
    try:
        x = float(v)
        return x if np.isfinite(x) else None
    except (TypeError, ValueError):
        return None


def _icsd_flag(v):
    s = str(v).strip() if v is not None else ""
    return s not in ("", "na", "None", "[]", "nan")


def load_raw(zip_path):
    with zipfile.ZipFile(zip_path) as z:
        return json.loads(z.read(z.namelist()[0]))


def build_table(records):
    """One row per JARVIS entry that has both gaps and both eps tensors (I1); all derived variables."""
    rows = []
    for d in records:
        go, gm = _f(d.get("optb88vdw_bandgap")), _f(d.get("mbj_bandgap"))
        eo = [_f(d.get(k)) for k in ("epsx", "epsy", "epsz")]
        em = [_f(d.get(k)) for k in ("mepsx", "mepsy", "mepsz")]
        if go is None or gm is None or None in eo or None in em:
            continue
        at = d["atoms"]
        els = list(at["elements"])
        lat = np.array(at["lattice_mat"], float)
        vol = abs(float(np.linalg.det(lat)))
        es = set(els)
        in_table = es <= set(VALENCE_A)
        nv_a = sum(VALENCE_A[e] for e in els) if in_table else np.nan
        nv_b = sum(VALENCE_B[e] for e in els) if in_table else np.nan
        try:
            spg = int(d.get("spg_number"))
        except (TypeError, ValueError):
            spg = -1
        rows.append({
            "jid": d["jid"], "formula_jarvis": d.get("formula"), "formula": reduced_formula_from_elements(els),
            "elements": " ".join(sorted(es)), "nat": len(els), "spg": spg,
            "crystal_system": crystal_system(spg) if spg > 0 else "unknown",
            "dim_class": d.get("dimensionality"), "magmom": _f(d.get("magmom_outcar")),
            "icsd": _icsd_flag(d.get("icsd")), "E_form": _f(d.get("formation_energy_peratom")),
            "Eg_O": go, "Eg_M": gm,
            "eps_O_x": eo[0], "eps_O_y": eo[1], "eps_O_z": eo[2],
            "eps_M_x": em[0], "eps_M_y": em[1], "eps_M_z": em[2],
            "eps_DFPT": _f(d.get("dfpt_piezo_max_dielectric_electronic")),
            "V": vol, "Nv_A": nv_a, "Nv_B": nv_b,
            "in_table1": in_table,
            "has_fblock": bool(es & FBLOCK), "has_noble": bool(es & NOBLE),
            "is_light": es <= LIGHT,
            "has_filled_d": bool(es & FILLED_D), "has_tm": bool(es & TM_GROUPS_3_10),
            "has_K_Ca": bool(es & {"K", "Ca"}),
            "family": anion_family(es),
        })
    df = pd.DataFrame(rows)
    df["eps_O"] = df[["eps_O_x", "eps_O_y", "eps_O_z"]].mean(axis=1)
    df["eps_M"] = df[["eps_M_x", "eps_M_y", "eps_M_z"]].mean(axis=1)
    df["Delta"] = df["Eg_M"] - df["Eg_O"]
    df["hbar_wp_A"] = physics.plasma_energy(df["Nv_A"], df["V"])
    df["hbar_wp_B"] = physics.plasma_energy(df["Nv_B"], df["V"])
    df["n_e_A"] = df["Nv_A"] / df["V"]
    with np.errstate(invalid="ignore", divide="ignore"):
        df["E_P"] = physics.penn_gap(df["hbar_wp_A"], df["eps_O"])
        df["E_P_B"] = physics.penn_gap(df["hbar_wp_B"], df["eps_O"])
        df["E_P_M"] = physics.penn_gap(df["hbar_wp_A"], df["eps_M"])
        df["u"] = physics.response_u(df["Delta"], df["E_P"])
        df["u_B"] = physics.response_u(df["Delta"], df["E_P_B"])
        df["y"] = physics.response_y(df["eps_O"], df["eps_M"])
        df["Y_O"] = np.log(df["eps_O"] - 1)
        df["Y_M"] = np.log(df["eps_M"] - 1)
        df["X_O"] = np.log(df["Eg_O"])
        df["X_M"] = np.log(df["Eg_M"])
        df["dX"] = np.log(df["Eg_M"] / df["Eg_O"])
        df["EgO_over_EP"] = df["Eg_O"] / df["E_P"]
    return df


EPS_COLS = ["eps_O_x", "eps_O_y", "eps_O_z", "eps_M_x", "eps_M_y", "eps_M_z"]


def flags(df, dims=("3D-bulk", "intercalated ion")):
    """Boolean columns for inclusion rules I2-I8 (I1 is implied by build_table)."""
    f = pd.DataFrame(index=df.index)
    f["I2"] = df["dim_class"].isin(dims)
    f["I3"] = df["magmom"].abs().lt(0.05) & df["magmom"].notna()
    f["I4"] = ~(df["has_fblock"] | df["has_noble"])
    f["I5"] = df["Eg_O"] >= 0.1
    f["I6"] = df["Delta"] >= 0.05
    f["I7"] = (df[EPS_COLS] > 1).all(axis=1) & (df[EPS_COLS] < 100).all(axis=1)
    f["I8"] = df["in_table1"]
    return f


def inclusion_flow(df, n_all_entries):
    f = flags(df)
    rows = [("all JARVIS-DFT 3D entries", n_all_entries, ""), ("I1 paired OPT+MBJ gaps and eps tensors", len(df), "")]
    cur = pd.Series(True, index=df.index)
    labels = {"I2": "I2 dimensionality in {3D-bulk, intercalated ion}", "I3": "I3 non-magnetic |magmom_outcar|<0.05",
              "I4": "I4 no f-block, no noble gas", "I5": "I5 Eg_O >= 0.1 eV", "I6": "I6 Delta >= 0.05 eV",
              "I7": "I7 1 < every eps component < 100", "I8": "I8 all elements in Table 1"}
    for k in ["I2", "I3", "I4", "I5", "I6", "I7", "I8"]:
        if k == "I6":
            pre = cur.copy()
            n_neg = int((pre & (df["Delta"] < 0)).sum())
            n_plc = int((pre & (df["Delta"] >= 0) & (df["Delta"] < 0.05)).sum())
        cur = cur & f[k]
        note = ""
        if k == "I6":
            note = f"excluded at this step: Delta<0: {n_neg}; 0<=Delta<0.05 (placebo pool before I7/I8): {n_plc}"
        rows.append((labels[k], int(cur.sum()), note))
    return pd.DataFrame(rows, columns=["step", "n_remaining", "note"]), cur


def populations(df):
    """Boolean masks for P_all, P_L, P_F, P_TM, P_placebo, ICSD and DFPT subsets (SAP §1, protocol §4)."""
    f = flags(df)
    base = f["I2"] & f["I3"] & f["I4"] & f["I5"] & f["I8"]
    p_all = base & f["I6"] & f["I7"]
    out = {
        "P_all": p_all,
        "P_L": p_all & df["is_light"],
        "P_F": p_all & df["has_filled_d"] & ~df["has_tm"],
        "P_TM": p_all & df["has_tm"],
        # Placebo: I1-I5, I8 and 0<=Delta<0.05; I7 also applied so that y is defined (AMENDMENTS A-03)
        "P_placebo": base & f["I7"] & (df["Delta"] >= 0) & (df["Delta"] < 0.05),
        "P_ICSD": p_all & df["icsd"],
        "P_DFPT": p_all & df["eps_DFPT"].notna() & (df["eps_DFPT"] > 1),
    }
    # S3: add 2D-bulk
    f3 = flags(df, dims=("3D-bulk", "intercalated ion", "2D-bulk"))
    out["P_all_S3"] = f3["I2"] & f3["I3"] & f3["I4"] & f3["I5"] & f3["I6"] & f3["I7"] & f3["I8"]
    out["P_L_S3"] = out["P_all_S3"] & df["is_light"]
    return out

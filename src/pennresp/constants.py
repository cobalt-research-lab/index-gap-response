"""Frozen constants for the paired OPT->MBJ permittivity-response study (protocol v1.0).

Every number here is copied from research/MATHEMATICAL_FORMULATION.md, research/EXPERIMENT_PROTOCOL.md or
research/STATISTICAL_ANALYSIS_PLAN.md (frozen 2026-11-30). Do not edit without an entry in research/AMENDMENTS.md.
"""
SEED = 20261130
N_BOOT = 4000            # cluster bootstrap resamples (SAP §2)
N_PERM = 1000            # NC1 permutations (SAP §7)
# eV * sqrt(Angstrom^3): hbar*sqrt(n e^2/(eps0 m_e)) with n in 1/Angstrom^3. AMENDMENTS A-26 (bug fix, v1.2): the
# frozen text and v1.0/v1.1 used 37.1324, which is not what its own CODATA definition gives (37.13277; CODATA 2018
# and 2022 agree to 1e-9). Relative error 9.85e-6; no decision changes.
HBAR_WP_CONST = 37.132766
HBAR_WP_CONST_V1_0 = 37.1324  # value used by runs before v1.2 (kept for the record)
HC_EV_UM = 1.2398419843  # eV*um, photon energy <-> vacuum wavelength

# Nominal interpretation bands (SAP §2), replaced by PC2-calibrated bands before confirmatory steps
NOMINAL_BANDS = {"L1": (0.9, 1.3), "L2": (1.8, 2.6), "L3": (2.7, 3.9)}
MEANINGFUL_DP = 0.3
MEANINGFUL_DELTA = 0.15
MEANINGFUL_RHO = 0.2
MEANINGFUL_MDARE_PP = 1.0

GROUP = {}
for g, els in {
    1: "H Li Na K Rb Cs", 2: "Be Mg Ca Sr Ba", 3: "Sc Y La", 4: "Ti Zr Hf", 5: "V Nb Ta", 6: "Cr Mo W",
    7: "Mn Tc Re", 8: "Fe Ru Os", 9: "Co Rh Ir", 10: "Ni Pd Pt", 11: "Cu Ag Au", 12: "Zn Cd Hg",
    13: "B Al Ga In Tl", 14: "C Si Ge Sn Pb", 15: "N P As Sb Bi", 16: "O S Se Te", 17: "F Cl Br I",
}.items():
    for e in els.split():
        GROUP[e] = g

# Table 1, convention A ("sp valence")
VALENCE_A = {
    "H": 1, "Li": 1, "Be": 2, "B": 3, "C": 4, "N": 5, "O": 6, "F": 7,
    "Na": 1, "Mg": 2, "Al": 3, "Si": 4, "P": 5, "S": 6, "Cl": 7, "K": 1, "Ca": 2,
    "Sc": 3, "Ti": 4, "V": 5, "Cr": 6, "Mn": 7, "Fe": 8, "Co": 9, "Ni": 10,
    "Y": 3, "Zr": 4, "Nb": 5, "Mo": 6, "Tc": 7, "Ru": 8, "Rh": 9, "Pd": 10,
    "La": 3, "Hf": 4, "Ta": 5, "W": 6, "Re": 7, "Os": 8, "Ir": 9, "Pt": 10,
    "Cu": 1, "Ag": 1, "Au": 1, "Zn": 2, "Cd": 2, "Hg": 2,
    "Ga": 3, "Ge": 4, "As": 5, "Se": 6, "Br": 7, "In": 3, "Sn": 4, "Sb": 5, "Te": 6, "I": 7,
    "Tl": 3, "Pb": 4, "Bi": 5, "Rb": 1, "Cs": 1, "Sr": 2, "Ba": 2,
}
FILLED_D = set("Cu Zn Ga Ge As Se Br Ag Cd In Sn Sb Te I Au Hg Tl Pb Bi".split())
# Convention B (Van Vechten upper bound): +10 per filled-d atom
VALENCE_B = {e: v + (10 if e in FILLED_D else 0) for e, v in VALENCE_A.items()}

LIGHT = set("H Li Be B C N O F Na Mg Al Si P S Cl K Ca".split())
FBLOCK = set("Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Th Pa U Np Pu Am Cm".split())
NOBLE = set("He Ne Ar Kr Xe Rn".split())
TM_GROUPS_3_10 = {e for e, g in GROUP.items() if 3 <= g <= 10}

# Pauling electronegativities (standard tabulation) used only for the anion-family heuristic (protocol §2)
PAULING = {
    "H": 2.20, "Li": 0.98, "Be": 1.57, "B": 2.04, "C": 2.55, "N": 3.04, "O": 3.44, "F": 3.98,
    "Na": 0.93, "Mg": 1.31, "Al": 1.61, "Si": 1.90, "P": 2.19, "S": 2.58, "Cl": 3.16, "K": 0.82, "Ca": 1.00,
    "Sc": 1.36, "Ti": 1.54, "V": 1.63, "Cr": 1.66, "Mn": 1.55, "Fe": 1.83, "Co": 1.88, "Ni": 1.91, "Cu": 1.90,
    "Zn": 1.65, "Ga": 1.81, "Ge": 2.01, "As": 2.18, "Se": 2.55, "Br": 2.96, "Rb": 0.82, "Sr": 0.95, "Y": 1.22,
    "Zr": 1.33, "Nb": 1.60, "Mo": 2.16, "Tc": 1.90, "Ru": 2.20, "Rh": 2.28, "Pd": 2.20, "Ag": 1.93, "Cd": 1.69,
    "In": 1.78, "Sn": 1.96, "Sb": 2.05, "Te": 2.10, "I": 2.66, "Cs": 0.79, "Ba": 0.89, "La": 1.10, "Hf": 1.30,
    "Ta": 1.50, "W": 2.36, "Re": 1.90, "Os": 2.20, "Ir": 2.20, "Pt": 2.28, "Au": 2.54, "Hg": 2.00, "Tl": 1.62,
    "Pb": 2.33, "Bi": 2.02,
}
ANION_CLASS = {"O": "oxide", "F": "fluoride", "Cl": "other_halide", "Br": "other_halide", "I": "other_halide",
               "S": "chalcogenide", "Se": "chalcogenide", "Te": "chalcogenide",
               "N": "pnictide", "P": "pnictide", "As": "pnictide", "Sb": "pnictide"}
CATION_GROUPS = {1, 2, 3, 12, 13, 14}

# Polymorph keywords (protocol §6.3): keyword -> allowed spg numbers (None = any)
POLYMORPH_KEYWORDS = [
    ("6h-sic", {186}), ("4h-sic", {186}), ("3c-sic", {216}),
    ("rutile", {136}), ("anatase", {141}), ("brookite", {61}), ("wurtzite", {186}),
    ("zinc blende", {216}), ("zincblende", {216}), ("sphalerite", {216}), ("diamond", {227}),
    ("rocksalt", {225}), ("rock-salt", {225}), ("fluorite", {225}), ("corundum", {167}), ("sapphire", {167}),
    ("α-quartz", {152, 154}), ("quartz", {152, 154}), ("calcite", {167}), ("aragonite", {62}),
    ("spinel", {227}), ("perovskite", None),
]
RII_BAD_DIVIDER = ["film", "amorphous", "liquid", "gas", "nanoparticle", "2d", "flake", "model", "simulation",
                   "monolayer"]
RII_BAD_PAGE = ["film", "amorphous", "nanoparticle", "thin", "liquid", "melt", "doped", "alloy", "%"]


def crystal_system(spg: int) -> str:
    if spg <= 2:
        return "triclinic"
    if spg <= 15:
        return "monoclinic"
    if spg <= 74:
        return "orthorhombic"
    if spg <= 142:
        return "tetragonal"
    if spg <= 167:
        return "trigonal"
    if spg <= 194:
        return "hexagonal"
    return "cubic"

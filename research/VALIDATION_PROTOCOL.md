# Validation protocol

## Route 1 — independent experimental data (primary validation; H5)
- Source: refractiveindex.info (commit e6d15e3, CC0) — measured indices from the original literature, entirely independent of JARVIS; experimental gaps from Matbench expt_gap (Zhuo 2018) for V1.
- Separation: no experimental value enters the development analyses (H1–H4); p̂_L is estimated without P_exp-specific tuning; the experimental arm only *evaluates* p̂_L and fixed limits (p = 1, 2) as predictors. No parameter is fitted on experimental data except p̂_exp itself, which is the validation estimand.
- Overlap check: list JARVIS jids used in P_exp and confirm the same jids' H1 contribution; report H1 with P_exp jids removed (sensitivity) to show the development estimate does not depend on them.
- Expected size ≤ 96 formulas (V2), ≤ 29 (V1). Precision limited; inconclusive outcomes will be reported as such.

## Route 2 — different calculation method (local fields; S7)
DFPT electronic permittivity (OptB88vdW, includes local-field effects) for the subset with `dfpt_piezo_max_dielectric_electronic`. Used to test whether conclusions about p depend on the IPA approximation. (MBJ has no DFPT counterpart; this is a partial check, stated as such.)

## Route 3 — held-out chemical families (S11)
Estimate p̂ leaving out each anion family; report the range. A conclusion that holds only for oxides will be restricted accordingly.

## What is not claimed
Internal bootstrap/cross-family checks are not external validation. Agreement of DFT levels with each other is not validation of physics. The experimental arm validates the *transfer* of the law to real crystals only within the matched set.

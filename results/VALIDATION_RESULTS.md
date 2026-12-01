# Validation results (spec §22; protocol research/VALIDATION_PROTOCOL.md)

`R` = `results/raw/run_20261201T022312Z` (primary run, v1.2; bug fixes A-25 and A-26 change none of the numbers below at the precision shown).

## Route 1 — independent experimental data (H5)
- Data: refractiveindex.info (commit e6d15e3; measured indices from the primary literature) and Matbench expt_gap (Zhuo et al. 2018). Independent of JARVIS. No experimental value enters H1–H4.
- n = 49 crystals (49 formulas) after the frozen matching and WDD-extrapolation rules with v1.1 integrity fixes; 15 with an experimental gap. Only 6 of 49 are light-element compounds, so H5 compares against P_all, as the SAP specifies.
- Result: OPT→experiment response exponent p̂_exp = 1.706 (95 % CI 1.463–1.974) with E_ref = MBJ gap; 1.296 (1.055–1.689) with E_ref = experimental gap (n = 15). The OPT→MBJ exponent in P_all is 2.638 (2.576–2.703); difference 0.932 (0.669–1.178), one-sided bootstrap p = 0.00025 (Holm 0.0010). p̂_exp lies between the calibrated L1 [0.965, 1.328] and L2 [2.030, 2.556] bands → **H5 not supported** (second condition fails). Source `R/06_experimental_h5/h5.json`.
- Like-for-like (exploratory, A-13/A-24): on the same 49 crystals the OPT→MBJ exponent is 1.959 (1.709–2.221); difference to p̂_exp 0.253 (0.096–0.393).
- Predictive comparison: raw MBJ permittivity gives the smallest median absolute relative error of n (3.44 %, 2.91–4.94); every OPT-based Penn correction is worse; Moss rule 13.44 %.
- Robustness of the validation result: v1.0-literal matching (n = 51) p̂_exp = 1.640 (1.360–1.925); polymorph re-assignment (n = 41) 1.759 (1.533–2.006); WDD window from 1.0 eV (n = 54) 1.642 (1.441–1.932); both (n = 45) 1.567 (1.378–1.849). Same qualitative conclusion in every variant.
- Overlap check: H1 without the P_exp entries 2.529 (2.411–2.651), n = 855 — the development estimate does not depend on them.

## Route 2 — different calculation method (local fields; S7)
DFPT electronic permittivity (OptB88vdW, with local fields) exists for 333 P_L and 1,586 P_all entries; median ε_DFPT/ε̄_IPA = 0.985 in P_all. In P_L: IPA estimate on the DFPT subset 2.416 (2.227–2.610); E_P from ε_DFPT 2.455 (2.268–2.645); with ln(ε_DFPT/ε̄_O) as covariate 2.443 (2.249–2.637), covariate coefficient 0.338 (0.112–0.582). Conclusions about p_eff do not depend on the local-field omission at the precision available (partial check: MBJ has no DFPT counterpart).

## Route 3 — held-out chemical families (S11)
Leaving out each anion family moves p̂_L between 2.449 (oxides out) and 2.606 ("other" out); P_all between 2.575 and 2.726. Family-specific estimates differ much more (P_all: halides 1.932, chalcogenides 2.317, pnictides 2.472, oxides 2.895, mixed-anion 2.932, fluorides 3.478), so p_eff is not a universal constant across chemistries.

## What is not claimed
Bootstrap and leave-family-out checks are internal. Agreement between DFT levels is not validation of physics. The experimental arm validates transfer only within 49 matched crystals, with polymorph assignments that need human checking.

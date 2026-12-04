# Amendment A-39: empirical within-material slope from pressure and temperature derivatives (post-review, new analysis)

Status: **frozen before any value was extracted into the analysis** (UTC time and SHA-256 of this file in `research/FREEZE_HASHES_A39.txt`).
Timing class: **post-review, new analysis, not confirmatory**. Nothing here changes H1–H5 or the A-38 results. `research/AMENDMENTS.md` is not edited; this file is the record of A-39.

Author: AI agent (delegated revision task, hard time box: data collection ends 12:15 CST, analysis 12:45 CST, 2026-12-04). No human scientific review of this plan has taken place.

## 0. Purpose and what had been seen before this plan was written

Purpose: a reviewer criticised the "level-of-theory" within slope β_W (OPT→MBJ gap swap at fixed structure) as an artificial contrast. A-39 replaces it with a physical one: how ε∞ of **one crystal** changes when its gap is changed by hydrostatic pressure (primary) or temperature (secondary), using **published measurements only**, and compares this within-material slope with the cross-material (Moss-type) slope.

Forking-path disclosure:
- Known to the agent before freezing (from the project files): β_exp = −1.162 (95 % CI −1.577 to −0.800), n = 24, Matbench gaps; β_OPT = −0.688 and β_MBJ = −1.027 on the same crystals [results/revision/experiment/LOG.md]; β_W = −0.569 (CI −0.593 to −0.546) and β_B = −0.926 (CI −0.949 to −0.901) at the MBJ level [results/key_numbers.json].
- The agent has general textbook knowledge that (i) direct gaps of tetrahedral semiconductors open under pressure and their refractive index falls, (ii) in ionic crystals such as alkali halides n can rise with pressure because density rises, and (iii) indirect X-valley gaps (e.g. Si) close slightly under pressure. **No numerical value from any source was read, extracted or tabulated in this session before this file was frozen.** The density correction (§2.2) and the small-denominator rule (§3.2) are written in anticipation of (ii) and (iii), not after seeing data.

## 1. Estimands

Notation: n = refractive index measured at a photon energy E_λ well below the gap; ε∞ ≈ n² (electronic, clamped-ion; valid where E_λ ≪ E_g and far above the phonon region); E_g = fundamental gap; B = isothermal (or adiabatic, flagged) bulk modulus; α_V = volumetric thermal expansion coefficient (= 3 α_L for cubic crystals; for non-cubic crystals α_V = 2α_⊥ + α_∥).

### 1.1 Primary: pressure (per crystal i)
- a_ε,i = d ln(ε∞ − 1)/dP = 2 n (dn/dP) / (n² − 1)   [GPa⁻¹]
- a_g,i = d ln E_g/dP = (dE_g/dP)/E_g   [GPa⁻¹]
- **β_P,i = a_ε,i / a_g,i** (raw, total within-material slope under pressure).
- n and dn/dP are taken at the longest wavelength the source reports that lies in the transparent electronic window (preferred: E_λ ≤ 0.5 E_g; allowed with flag: 0.5 E_g < E_λ ≤ 0.8 E_g; excluded above 0.8 E_g). If n itself is not given by the dn/dP source, n at the same wavelength is taken from refractiveindex.info (CC0) or another open source, recorded in the CSV.
- E_g: the fundamental gap at ambient pressure and the same temperature as dE_g/dP (or room temperature). Each row records whether the source's gap is direct or indirect. For an indirect-gap crystal, the primary uses the fundamental (indirect) gap; the lowest direct gap (E0) is used in a sensitivity analysis S_dir when its pressure coefficient is available.
- Linear coefficients only: where the source gives a quadratic fit E(P) = E0 + bP + cP², the linear coefficient b (low-pressure limit) is used.

### 1.2 Density-corrected (Penn-gap channel)
From Y = ln(ε − 1) = 2 ln ħω_p − 2 ln E_P and ħω_p ∝ √(N_v/V): 2 d ln ħω_p/dP = −d ln V/dP = 1/B.
- a_ε,i^corr = a_ε,i − 1/B_i = −2 d ln E_P/dP
- **β_P,i^corr = a_ε,i^corr / a_g,i**.
This removes the change in valence-electron density at fixed electron count and is the closest physical analogue of the level-swap β_W, which is computed at fixed structure (fixed ħω_p). The raw β_P is the analogue of a cross-material slope that lets density co-vary.

### 1.3 Secondary: temperature (per crystal i, near 300 K)
- a_ε,i^T = 2 n (dn/dT)/(n² − 1); a_g,i^T = (dE_g/dT)/E_g, with dE_g/dT evaluated at the temperature of the dn/dT data (from a Varshni or Bose–Einstein fit if the source gives parameters: dE/dT = −αT(T+2β)/(T+β)² for Varshni E = E0 − αT²/(T+β)), or a quoted linear coefficient.
- β_T,i = a_ε,i^T / a_g,i^T (raw); density-corrected: a_ε,i^T,corr = a_ε,i^T + α_V,i (since d ln n_e/dT = −α_V), β_T,i^corr = a_ε,i^T,corr / a_g,i^T.
- Named confounders (stated, not removed): (1) electron–phonon renormalisation of the gap (Fan and Debye–Waller terms) dominates dE_g/dT and is not a uniform shift of the transition spectrum, so dE_g/dT need not track the mean (Penn) gap; (2) thermal expansion (removed to first order by the α_V correction, which leaves the volume-dependent part of the gap shift inside a_g^T); (3) temperature dependence of oscillator strengths and of the infrared (ionic) tail at long wavelengths. β_T is therefore secondary and descriptive.

## 2. Pooled estimates
For each of {raw P, corrected P, raw T, corrected T}, over crystals with usable data:
1. **Median of per-crystal ratios** β_i, over crystals with |a_g,i| ≥ 0.002 GPa⁻¹ (pressure) or |a_g,i^T| ≥ 2×10⁻⁵ K⁻¹ (temperature) (small-denominator rule, §3.2).
2. **Through-origin regression** of a_ε,i on a_g,i over all usable crystals: β̂ = Σ a_g a_ε / Σ a_g². This is the primary pooled estimate (it does not need the small-denominator rule; crystals with small a_g get little weight).
3. 95 % CIs: percentile bootstrap over crystals, 4,000 resamples, numpy default_rng(20261204). Resamples with Σ a_g² = 0 are dropped. One row per crystal (if several sources give a value for the same crystal, use the tier-best source, then the median across sources of equal tier; all rows are kept in the CSV).
4. Sensitivity: tier A only; excluding crystals with E_λ > 0.5 E_g; S_dir (§1.1); leave-one-crystal-out range of β̂.

## 3. Inclusion, tiers, exclusions
### 3.1 Inclusion (all must hold)
- Same crystal and phase for n, dn/dP (or dn/dT), E_g and dE_g/dP (or dE_g/dT), and B (or α); different sources allowed. Pressure data from the low-pressure limit of the ambient phase (below any phase transition).
- Each value read from the source document (table, figure caption, text or abstract), with DOI or URL and location recorded. **No value from memory.** Values that could only be read off a plot by eye are flagged `from_figure` and placed in tier B.
- Units converted to GPa⁻¹, eV, K⁻¹; conversions recorded (1 kbar = 0.1 GPa; 1 Mbar = 100 GPa).
- Electronic ε only: amorphous materials, liquids, glasses and mixed crystals (alloys) are excluded; ε0 (static, ionic) data are excluded.
### 3.2 Small denominator
Per-crystal ratios with |a_g| below the thresholds of §2.1 are not reported as ratios (the ratio is unstable); those crystals still enter the regression.
### 3.3 Tiers
- **Tier A**: all four quantities (n, dn/dP or dn/dT, E_g, dE_g/dP or dE_g/dT) from primary measurements read in an open document, E_λ ≤ 0.5 E_g, and the gap is the fundamental gap.
- **Tier B**: any of: one quantity from a review/handbook compilation rather than the primary paper; 0.5 E_g < E_λ ≤ 0.8 E_g; value read from a figure; gap pressure coefficient from a different gap (e.g. direct gap of an indirect crystal) used in the primary because nothing else exists (flagged); adiabatic vs isothermal B mismatch is **not** a downgrade (difference < few %).
- **Excluded**: E_λ > 0.8 E_g; different phase/polytype; theoretical (DFT) derivatives; values that cannot be read in the source.
Verification: DOIs checked at Crossref (api.crossref.org) where a DOI exists; failed checks are recorded.

## 4. Comparisons
Pooled β_P (raw and corrected; through-origin primary) and β_T are compared, by CI overlap (descriptive; no new test), with: β_exp = −1.162 (−1.577 to −0.800); β_MBJ = −1.027; β_B = −0.926 (−0.949 to −0.901); β_W = −0.569 (−0.593 to −0.546). Differences β_P^corr − β_exp are given with a CI from independent bootstraps (β_exp bootstrap distribution is not stored here, so the difference CI uses a normal approximation with SE from each 95 % CI width / 3.92; stated as approximate).

## 5. Decision rules and allowed claims
Let β* = pooled through-origin β_P^corr (the primary estimate) with 95 % CI [L, U], and N = number of crystals entering it.
- If **N < 5**: descriptive only. Allowed claim: "a small set of N crystals gives within-material slopes of …"; no statement about weaker/stronger coupling.
- If N ≥ 5:
  - **"Within-material coupling is weaker than cross-material (experimental)"** is allowed only if L > −0.800 (β* CI lies wholly above the upper bound of the β_exp CI, i.e. less negative). If L > −1.162 but L ≤ −0.800, the allowed wording is "the within-material slope is less negative than the experimental cross-material point estimate; the intervals overlap".
  - Against β_B (MBJ cross, −0.926): "weaker" requires L > −0.901.
  - If U < β_exp lower bound (−1.577): "stronger".
  - "Consistent with the level-swap β_W" if −0.569 ∈ [L, U].
  - Otherwise: "not distinguishable".
- If raw and corrected β_P disagree in sign or in the decision, the claim is restricted to the corrected (fixed-density) version, and the raw result is reported as showing the density channel.
- β_T can only be cited as supporting/contradicting context, never as the basis of a claim, because of the confounders in §1.3.
- Any claim must state N, the tiers, and that the data are a convenience sample of crystals with open published pressure/temperature derivatives.

## 6. Outputs
- `results/revision/empirical/data/*.csv` (source columns: source_id, doi_or_url, location, conditions, units, raw_value, converted value, tier, notes); `results/revision/empirical/data/sources.csv` (one row per source with Crossref check).
- `scripts/empirical/analyse.py`; results JSON and figures in `results/revision/empirical/`; LOG at `results/revision/empirical/LOG.md`.
- Raw downloads: none kept beyond extraction (no full PDFs stored); no file over 20 MB.

# Statistical analysis plan (SAP) — frozen v1.0, 2026-11-30

Applies to the study frozen in RESEARCH_FREEZE.md. Equations in MATHEMATICAL_FORMULATION.md. Nothing here was chosen after looking at any relationship between ε and E_g. This is a retrospective analysis plan, **not** a preregistration.

## 1. Populations
- **P_all** (primary population): JARVIS entries passing inclusion rules I1–I8 (EXPERIMENT_PROTOCOL.md §3); probe count 4,567 (3,313 reduced formulas).
- **P_L** (primary analysis set): P_all entries whose elements are all in {H, Li, Be, B, C, N, O, F, Na, Mg, Al, Si, P, S, Cl, K, Ca}; probe count 861 (463 formulas).
- **P_F**: P_all entries containing ≥ 1 of {Cu, Zn, Ga, Ge, As, Se, Br, Ag, Cd, In, Sn, Sb, Te, I, Au, Hg, Tl, Pb, Bi} and no element of groups 3–10.
- **P_TM**: P_all entries containing ≥ 1 element of groups 3–10 (descriptive only).
- **P_placebo**: entries passing I1–I5 and I8 but with 0 ≤ Δ < 0.05 eV.
- **P_exp**: P_all entries matched to refractiveindex.info crystals (EXPERIMENT_PROTOCOL.md §6); ≤ 96 formulas.

Unit of analysis: JARVIS entry. Cluster: reduced formula (all CIs). Equal weight per entry in primary analyses; S5 uses one entry per formula.

## 2. Primary estimand and test (H1)
- Estimand: p_eff,L, the slope of y on u through the origin in P_L (Eq. 1).
- Estimator: OLS through the origin, p̂ = Σ u_i y_i / Σ u_i².
- Interval: cluster (reduced-formula) bootstrap, 4,000 resamples, percentile 95% CI; seed 20261130.
- Decision rule: **supported** if the 95% CI lies inside the calibrated L2 band; **rejected** if the 95% CI lies entirely outside the L2 band (report which side and which other band it lies in); otherwise **inconclusive**.
- Nominal bands before calibration: L1 [0.9, 1.3], L2 [1.8, 2.6], L3 [2.7, 3.9].
- Meaningful effect: a difference of ≥ 0.3 in p_eff (≈ 15 % of the L2 value) is the smallest physically meaningful distinction (it separates the limits after allowing for c).
- Assumption checks: residual vs u plot (linearity through origin; a significant intercept |a| > 0.02 in the with-intercept fit is reported), residual vs E_g,O/E_P (κ heterogeneity), influence (Cook's distance > 4/n listed).
- Robust companions (reported, not decision-making): Theil–Sen-through-origin = median_i(y_i/u_i) for u_i ≥ 0.02; Huber M-estimate (k = 1.345).

## 3. Secondary hypotheses (Holm–Bonferroni across H2–H5 at family α = 0.05; each test two-sided unless stated)
**H2 within vs between.** β_W (first-difference slope, P_all) and β_B (OLS of ln(ε̄_M − 1) on ln E_g,M with intercept, P_all). Estimand δ = β_W − β_B; cluster bootstrap 95% CI and bootstrap p-value for δ = 0. Meaningful |δ| ≥ 0.15. Also report Penn decomposition of β_B into 2·b(ln ħω_p|X) and −2·b(ln E_P|X). Interpretation per SCIENTIFIC_FRAMEWORK §7. Equivalence statement (|δ| < 0.15) only if the 90% CI lies within ±0.15.

**H3 super-Mossian.** In P_all with Δ ≥ 0.3 eV: r_i = residual from the H2 between fit; b_i = −y_i / ln(E_g,M/E_g,O). Test Spearman ρ(r, b) < 0 (one-sided, pre-specified direction); meaningful ρ ≤ −0.2; CI by cluster bootstrap. Alternative-route check: ρ(r, ln ħω_p) reported. Supported if ρ ≤ −0.2 with 95% CI upper bound < 0; rejected if the 95% CI lower bound > −0.1.

**H4 filled-d bracket.** p̂_F,A and p̂_F,B (Eq. 1 with conventions A and B) and p̂_L. Supported if p̂_F,A < p̂_L < p̂_F,B with bootstrap 95% CIs of (p̂_L − p̂_F,A) and (p̂_F,B − p̂_L) both above 0. Report implied D = (ħω_p needed / ħω_p,A)² that makes p_F = p_L (descriptive).

**H5 experimental transfer (validation arm).** In P_exp: p̂_exp (Eq. 1 with u_exp, E_ref = MBJ gap; V2) and V1 (E_ref = Matbench gap). Test p_eff,all − p_exp > 0 (one-sided) with meaningful difference ≥ 0.3; CI by cluster bootstrap over formulas. Supported if the 95% CI of the difference is above 0 and p̂_exp's 95% CI overlaps the L1 band or lies below it.

## 4. Calibration of bands from positive control PC2 (done before any confirmatory analysis)
Run PC2 (EXPERIMENT_PROTOCOL.md §8). Let c₁₀, c₉₀ be the 10th/90th percentiles of c = p̂_PC2/p across synthetic spectra under exact L1/L2/L3 transformations. Calibrated band for limit k: [k·c₁₀ − 0.1, k·c₉₀ + 0.1]. If calibrated bands overlap, the overlap region is declared "non-discriminating" before analysis. The calibrated bands are written to `results/calibrated_bands.json` and frozen (with timestamp) before step 9 of the protocol. If c₉₀ > 1.5 the primary interpretation switches from band membership to the ratio test p_eff,L / p_exp (pre-declared fallback).

## 5. Additional pre-specified analyses
- **B (baselines for H5)**: predictors of ε_exp: B1 raw OPT; B2 raw MBJ; B3 OPT + Eq. (1) with p̂_L and E_ref = MBJ gap; B4 OPT + Eq. (1) p = 2; B5 OPT + Eq. (1) p = 1; B6 Moss rule n⁴E_g = 95 eV with E_ref; B7 Penn with E_P,O scaled to E_P,O + (E_ref − E_g,O) is B4. Metric: median absolute relative error of n (MdARE) with paired cluster-bootstrap CIs of differences vs B2. Meaningful improvement: ≥ 1 percentage point.
- **Heterogeneity (S12)**: p_eff by quintile of E_g,O/E_P (κ-edge-localization signature: decreasing p_eff with decreasing E_g/E_P), by chemical family, by crystal system; interaction test via bootstrap of slope differences (descriptive).

## 6. Sensitivity analyses (descriptive; no hypothesis tests; reported in full)
S1 per-component pairs (x, y, z) with material-level cluster bootstrap; S2 drop "intercalated ion"; S3 add "2D-bulk"; S4 ICSD-tagged only; S5 one entry per reduced formula (lowest formation_energy_peratom); S6 Δ ≥ 0.2 and ≥ 0.5 eV, E_g,O ≥ 0.5 and ≥ 1.0 eV; S7 local fields: in the DFPT subset, add ln(ε_DFPT/ε̄_O) as covariate and report change in p̂, and repeat H1 with E_P computed from ε_DFPT; S8 Theil–Sen and Huber; S9 drop K, Ca; S10 cap ε̄ ≤ 20; S11 leave-one-anion-family-out; S12 heterogeneity as above; S13 with-intercept model.

## 7. Controls
- NC1 permutation: within strata of OPT-gap decile × anion family, permute MBJ partners (ε̄_M, E_g,M) 1,000 times; recompute y and u from the mismatched pairs, p̂ and the uncentred R² of Eq. (1). Pass if the real R² exceeds the 99th percentile of the permutation R² distribution (pairing carries the signal). Report the full permutation distributions of p̂ and R².
- NC2 placebo: in P_placebo, median |y| and its bootstrap CI; pass if median |y| < 0.02 (i.e., < 2 % change in ε − 1). Failure means MBJ alters ε independent of Δ (reported as a threat to H1 interpretation).
- NC3 sign concordance: share of y > 0 among Δ ≥ 0.3 eV; expected > 0.9.
- PC1 statistical recovery and PC2 physical calibration (EXPERIMENT_PROTOCOL.md §8). PC1 pass: |bias| < 0.05 and 95% CI coverage 92–98 % for p ∈ {1, 2, 3}.

## 8. Missing data
Missing ε or gap at either level → entry not in the paired set (complete-case by design; counts reported). For P_exp, pages failing the WDD extrapolation criteria are dropped; materials with no surviving page are dropped (counts reported). No imputation.

## 9. Multiplicity
H1 primary at α = 0.05 (two-sided CI-based decision). H2–H5 Holm-adjusted (family of 4). Sensitivity analyses and heterogeneity are descriptive; no p-values reported for them except where needed for transparency, labelled exploratory.

## 10. Reporting
Statistics in the journal's format: statistic (df) = value, p = value, effect size = value, 95% CI. n for every analysis. No "no difference" claims; use "we found little credible evidence that…" unless an equivalence CI is within the pre-stated margin. All analyses, including failures and unfavourable sensitivity results, appear in results files.

## 11. Achievable precision (planning, not results)
With n = 861 in P_L and u spanning ~0.02–0.4, a residual SD of 0.05 in y gives SE(p̂) ≈ 0.05/√(Σu²) ≈ 0.05/√(861·0.02) ≈ 0.01 before clustering; with design effect ≤ 4 the CI half-width ≈ 0.04 — far narrower than the 0.3 meaningful difference. The experimental arm (n ≈ 50–90) is the precision bottleneck: half-width ≈ 0.2–0.4 expected; H5 may be inconclusive, which will be reported as such.

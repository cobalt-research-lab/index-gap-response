# Results summary — every pre-specified result, including failures

Protocol v1.0 frozen 2026-11-30T21:45:18Z; executed 2026-11-30 22:00–22:10 UTC **without prior human scientific review** (provenance/SCIENTIFIC_DECISION_LOG.md #12); rerun on 2026-12-01 UTC as v1.2 after the bug fixes A-25 and A-26. Amendments: research/AMENDMENTS.md (A-01…A-35). `R` = `results/raw/run_20261201T022312Z` (primary, v1.2). All numbers are v1.2 values (`results/key_numbers.json`; the values that changed from v1.1 are listed in `results/tables/v1_2_changed_key_numbers.csv`); no decision changed. Rounded to 3 decimals here; full precision in the cited files and `results/key_numbers.json`. All CIs are 95 % percentile intervals from 4,000 cluster-bootstrap resamples by reduced formula unless stated.

## Populations
P_all 4,468 entries (3,240 formulas); P_L 861 (463); P_F 2,228 (1,728); P_TM 1,085 (827); placebo 82 (80); P_exp 49 crystals (49 formulas; 15 with an experimental gap). Source: `R/01_build/population_counts.json`, `R/06_experimental_h5/h5.json`.

## Calibration and positive controls (SYNTHETIC)
- PC2: c₁₀ = 1.065, c₉₀ = 1.228 → calibrated bands L1 [0.965, 1.328], L2 [2.030, 2.556], L3 [3.096, 3.784]; no overlap; no fallback (`results/calibrated_bands.json`).
- Single-oscillator analytic check: max error 4.4 × 10⁻¹⁶ (pass).
- **PC1: FAILED** (coverage 0.838 / 0.810 / 0.812 for p = 1 / 2 / 3; bias −0.009 / −0.017 / −0.028, within the 0.05 limit). Cause located post hoc: valence-count error in ħω_p (coverage nominal without it). `R/02_controls_calibration/pc1_summary_SYNTHETIC.csv`, `results/tables/pc1_diagnostic_SYNTHETIC.csv`.

## Negative controls
- NC1 permutation: pass in P_L (real uncentred R² 0.887 vs 99th percentile of 1,000 within-stratum permutations 0.558) and P_all (0.747 vs 0.506). `R/07_nc1_sensitivity/nc1_summary.csv`.
- **NC2 placebo: FAILED** — median |y| = 0.110 (95 % CI 0.082–0.121) in 82 entries with 0 ≤ Δ < 0.05 eV; pass required < 0.02. MBJ changes ε̄ − 1 by about 10 % even when the gap barely changes. `R/03_nc2_nc3/nc2_nc3.json`.
- NC3 sign concordance: 98.7 % of 4,088 entries with Δ ≥ 0.3 eV have y > 0 (pass, > 90 %).

## Hypotheses (decisions per SAP rules; Holm across H2–H5; `R/08_summary/decisions.json`)
| | Estimate (95 % CI) | n | p (raw / Holm) | Decision |
|---|---|---|---|---|
| **H1** p_eff,L | 2.522 (2.411–2.644) | 861 entries, 463 formulas | — | **Inconclusive**: CI overlaps the upper edge of calibrated L2 [2.030, 2.556]; excludes L1 and L3 bands |
| **H2** δ = β_W − β_B | 0.357 (0.326–0.386); β_W = −0.569 (−0.593, −0.546); β_B = −0.926 (−0.949, −0.901); 90 % CI of δ 0.331–0.382 | 4,468 | 0.0005 / 0.0015 | **Supported** (CI excludes 0, \|δ\| ≥ 0.15) |
| **H3** Spearman ρ(r, b) | 0.017 (−0.020 to 0.053) | 4,088 (2,934 formulas) | 0.804 / 1.0 | **Rejected** (CI lower bound > −0.1) |
| **H4** p_L − p_F,A; p_F,B − p_L | −0.208 (−0.358 to −0.059); 1.243 (1.073–1.413); p_F,A = 2.729 (2.639–2.821), p_F,B = 3.765 (3.642–3.892) | 861 / 2,228 | 0.996 / 1.0 | **Rejected** (p_F,A > p_L: bracket violated) |
| **H5** p_eff,all − p_exp (E_ref = MBJ gap) | 0.932 (0.669–1.178); p_exp = 1.706 (1.463–1.974); p_eff,all = 2.638 (2.576–2.703) | 49 crystals | 0.00025 / 0.0010 | **Not supported**: difference > 0 and > 0.3, but p_exp's CI lies above the L1 band |

Secondary details: Penn decomposition of β_B: 2b(ln ħω_p) = +0.278 (0.248–0.307), −2b(ln E_P,M) = −1.203 (−1.241 to −1.165). Density-route check ρ(r, ln ħω_p) = 0.041 (−0.003 to 0.088). Implied D for P_F = 0.838 (descriptive; < 1). H5 with E_ref = Matbench gap (V1): p_exp = 1.296 (1.055–1.689), n = 15; difference 1.342 (0.938–1.587).

H5 v1.0-literal (before A-18–A-20): p_exp = 1.640 (1.360–1.925), n = 51; difference 0.998 (0.719–1.280); same decision. `results/tables/h5_v1_0_vs_v1_1.csv`.

## H1 assumption checks (`R/04_h1/h1.json`)
With-intercept fit (S13): intercept 0.088 (0.044–0.133; flag |a| > 0.02 raised), slope 1.980 (1.636–2.333). Residuals decrease with u (Spearman −0.342) and with E_g,O/E_P (−0.354). 62 entries with Cook's D > 4/n. Robust companions: Theil–Sen-through-origin 2.702, Huber 2.541. Uncentred R² 0.887.

## Baselines for experimental n (MdARE, %, n = 49; `R/06_experimental_h5/baselines_mdare.csv`)
B1 raw OPT 12.01 (10.74–13.62); **B2 raw MBJ 3.44 (2.91–4.94)**; B3 OPT + Penn p̂_L 6.45 (5.60–7.86); B4 OPT + Penn p = 2 4.99 (3.61–6.40); B5 OPT + Penn p = 1 5.80 (4.87–7.47); B6 Moss 13.44 (8.26–16.55). Differences vs B2 (pp): B3 +3.01 (1.64–4.64); B4 +1.55 (−0.37 to 2.52); B5 +2.35 (0.86–4.04). No OPT-based correction beat raw MBJ.

## Sensitivity (S1–S13; descriptive; `results/tables/sensitivity_S1_S13.csv`)
p̂ in P_L ranged from 1.980 (S13, with intercept) to 3.031 (S2, "3D-bulk" label only, n = 244). Most variants (S1, S3–S7, S10, S11) stay in 2.42–2.61 with CIs overlapping the upper L2 edge. S2 and S9 (drop K, Ca: 2.843) lie above L2. S12 heterogeneity: p̂ falls from 2.936 (Q1 of E_g,O/E_P) to 2.045 (Q5) in P_L; Q5 − Q1 = −0.891 (−1.229 to −0.602). Families in P_all range from 1.932 (Cl/Br/I halides) to 3.478 (fluorides).

## Post-hoc exploratory (labelled; no decisions)
- δ is 0.307–0.364 across S-variants and 0.315 in P_L, but **0.094 (0.069–0.117) when the cross-section is taken at the OPT level** (`results/tables/exploratory_x1_delta_variants.csv`).
- Like-for-like on the 49 crystals: p̂_eff(MBJ) − p̂_exp = 0.253 (0.096–0.393).
- Experimental-arm variants (polymorph re-assignment, window from 1.0 eV, both): p_exp 1.567–1.759; H5 outcome unchanged (`results/tables/exploratory_h5_variants.csv`).
- Offset model by family in P_L: intercepts 0.06–0.40 in most families (`results/tables/exploratory_x3_offset_model_by_family_P_L.csv`).

## Independent verification
All central numbers reproduced by a separate standard-library implementation (`results/tables/independent_check.csv`).

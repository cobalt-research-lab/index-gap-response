# Independent verification and code audit (v1.2)

Date: 2026-12-01 (UTC). Performed by an AI agent; **not a human review**. Nothing here changes a pre-specified decision.

## 1. Reproduction
- Raw inputs restored with `sh scripts/fetch_data.sh`; all three SHA-256 checksums matched (JARVIS f9e0a330…f7f5, refractiveindex.info fcfe11b5…5c3d, Matbench 783e7d14…75b2).
- Unit tests: 17/17 passed before any change (19/19 after the two tests added for A-25 and A-26).
- `scripts/run_pipeline.py` rerun into `results/raw/run_20261201T020727Z` with the unchanged v1.1 code: every output file is identical to the primary run `results/raw/run_20261130T220733Z` (gzip files compared after decompression), except the timestamps in `checksums_and_env.json`, `calibrated_bands.json`, `decisions.json` and the `DONE` files. All 220 key numbers sourced from the primary run therefore reproduce exactly.
- The exploratory scripts rerun on that folder: `exploratory_h2_h5` identical; `exploratory_experimental` identical except last-bit differences (≤ 9 × 10⁻¹⁶ in ε_exp, y_exp and two CI bounds) caused by iterating a Python set when averaging biaxial pages (hash-seed dependent; see A-27). No reported number is affected.

## 2. Independent re-implementation
`scripts/verify/independent_check.py` was written from the frozen protocol text and amendments only. It does not import `src/`; it reads the JARVIS zip, the refractiveindex.info tarball (catalogue parsed with `yaml.safe_load` instead of the pipeline's line parser) and the Matbench file directly, re-derives every variable, and uses its own cluster bootstrap (2,000 resamples, MT19937 generator, seed 424242; the pipeline uses 4,000 resamples of PCG64 seeded with 20261130). Comparison: `scripts/verify/compare_independent.py`; outputs in `results/raw/verify_20261201T022701Z/` (copy: `paperorchestra/raw_materials/data/table_independent_verification_v1_2.csv`). Compared against the v1.2 primary run `results/raw/run_20261201T022312Z` (after the A-25/A-26 fixes). Run against the v1.1 folder with the frozen constant (`results/raw/verify_20261201T021436Z`), the agreement pattern was the same. The A-25 bug was found by reading the code, not by this comparison: its effect on the ratio CI (about 0.01) is within the Monte Carlo error of a 2,000-resample check; it was confirmed by replaying the pipeline's own random stream (`code_audit_checks.json`, `h5_ratio_ci`).

Agreement rules: counts must be equal; point estimates must agree to 10⁻⁷ relative (the independent code takes the plasma constant from `scipy.constants`, a 7 × 10⁻⁹ relative difference from the pipeline's 37.132766); CI endpoints agree if |difference| ≤ 3 combined Monte Carlo SEs, where the MC SE of each endpoint is estimated by resampling the independent bootstrap draws and the pipeline's (B = 4,000) is taken as that SE/√2. z = difference / combined MC SE.

**Result: 49 of 51 compared quantities agree; all 24 compared CIs agree (max |z| = 2.9).** The two rows that do not agree are the literal-reading variant of the experimental arm (last two rows), explained in §2.1.

| Quantity | Pipeline (95% CI, B = 4,000) | Independent (95% CI, B = 2,000) | Point agrees | CI agrees (z_lo, z_hi) |
|---|---|---|---|---|
| flow_all entries | 93,902 | 93,902 | yes |  |
| flow_I1 | 18,504 | 18,504 | yes |  |
| flow_I2 | 16,091 | 16,091 | yes |  |
| flow_I3 | 13,280 | 13,280 | yes |  |
| flow_I4 | 10,704 | 10,704 | yes |  |
| flow_I5 | 4,763 | 4,763 | yes |  |
| flow_I6 | 4,560 | 4,560 | yes |  |
| flow_I7 | 4,545 | 4,545 | yes |  |
| flow_I8 | 4,468 | 4,468 | yes |  |
| flow_Delta_negative_at_I6 | 119 | 119 | yes |  |
| flow_placebo_pool_at_I6 | 84 | 84 | yes |  |
| n_P_all | 4,468 | 4,468 | yes |  |
| n_formulas_P_all | 3,240 | 3,240 | yes |  |
| n_P_L | 861 | 861 | yes |  |
| n_formulas_P_L | 463 | 463 | yes |  |
| n_P_F | 2,228 | 2,228 | yes |  |
| n_formulas_P_F | 1,728 | 1,728 | yes |  |
| n_P_TM | 1,085 | 1,085 | yes |  |
| n_formulas_P_TM | 827 | 827 | yes |  |
| n_P_placebo | 82 | 82 | yes |  |
| n_formulas_P_placebo | 80 | 80 | yes |  |
| H1_p_eff_L | 2.5216 (2.4109, 2.6441) | 2.5216 (2.4078, 2.6376) | yes | yes (-0.8, -1.2) |
| H1_with_intercept_a | 0.0877 (0.0441, 0.1327) | 0.0877 (0.0417, 0.1306) | yes | yes (-2.1, -1.4) |
| H1_with_intercept_slope | 1.9801 (1.6359, 2.3332) | 1.9801 (1.6463, 2.3423) | yes | yes (+1.2, +0.6) |
| beta_W | -0.5689 (-0.5927, -0.5462) | -0.5689 (-0.5937, -0.5475) | yes | yes (-1.1, -2.0) |
| beta_B | -0.9257 (-0.9487, -0.9015) | -0.9257 (-0.9490, -0.9018) | yes | yes (-0.2, -0.3) |
| alpha_B | 2.0906 (2.0613, 2.1188) | 2.0906 (2.0614, 2.1203) | yes | yes (+0.1, +0.9) |
| delta | 0.3568 (0.3261, 0.3862) | 0.3568 (0.3254, 0.3865) | yes | yes (-0.5, +0.3) |
| rho_r_b | 0.0171 (-0.0203, 0.0534) | 0.0171 (-0.0191, 0.0548) | yes | yes (+0.9, +0.7) |
| rho_r_lnwp | 0.0413 (-0.0033, 0.0881) | 0.0413 (-0.0053, 0.0907) | yes | yes (-0.8, +1.4) |
| p_FA | 2.7292 (2.6392, 2.8205) | 2.7292 (2.6398, 2.8255) | yes | yes (+0.1, +1.3) |
| p_FB | 3.7645 (3.6421, 3.8921) | 3.7645 (3.6444, 3.8955) | yes | yes (+0.5, +1.0) |
| d_L_minus_FA | -0.2075 (-0.3575, -0.0587) | -0.2075 (-0.3564, -0.0526) | yes | yes (+0.2, +1.2) |
| d_FB_minus_L | 1.2429 (1.0725, 1.4135) | 1.2429 (1.0731, 1.4167) | yes | yes (+0.1, +0.5) |
| p_L_joint | 2.5216 (2.4024, 2.6447) | 2.5216 (2.4085, 2.6467) | yes | yes (+1.5, +0.4) |
| n_H3 | 4,088 | 4,088 | yes |  |
| NC2_placebo_median_abs_y | 0.1101 (0.0817, 0.1209) | 0.1101 (0.0817, 0.1223) | yes | yes (-0.0, +0.8) |
| NC2_placebo_median_y | 0.0911 | 0.0911 | yes |  |
| n_P_exp | 49 | 49 | yes |  |
| n_formulas_P_exp | 49 | 49 | yes |  |
| n_V1 | 15 | 15 | yes |  |
| H5_p_all | 2.6382 (2.5758, 2.7034) | 2.6382 (2.5757, 2.7021) | yes | yes (-0.1, -0.5) |
| H5_p_exp_V2 | 1.7058 (1.4628, 1.9737) | 1.7058 (1.4711, 1.9631) | yes | yes (+0.8, -1.5) |
| H5_p_exp_V1 | 1.2963 (1.0551, 1.6893) | 1.2963 (1.0531, 1.6896) | yes | yes (-0.3, +0.0) |
| H5_p_eff_MBJ_on_Pexp | 1.9586 (1.7093, 2.2215) | 1.9586 (1.7123, 2.2105) | yes | yes (+0.3, -1.2) |
| H5_diff_V2 | 0.9324 (0.6691, 1.1778) | 0.9324 (0.6832, 1.1737) | yes | yes (+1.7, -0.5) |
| H5_diff_V1 | 1.3419 (0.9384, 1.5872) | 1.3419 (0.9440, 1.5933) | yes | yes (+0.4, +0.8) |
| H5_ratio_pL_over_pexpV2_pL_resampled | 1.4782 (1.2662, 1.7297) | 1.4782 (1.2793, 1.7262) | yes | yes (+1.6, -0.3) |
| n_P_exp_literal_suffixes | 49 | 49 | yes |  |
| H5_p_exp_V2_literal_suffixes | 1.7058 (1.4628, 1.9737) | 1.6979 (1.4677, 1.9506) | **no** | yes (+0.4, -2.9) |
| H5_diff_V2_literal_suffixes | 0.9324 (0.6691, 1.1778) | 0.9403 (0.6944, 1.1803) | **no** | yes (+2.8, +0.3) |

Rows `flow_*` are the inclusion counts after each rule I1–I8; `p_L_joint` is p̂_L inside the joint H2–H4 bootstrap; H5 rows use E_ref = TB-mBJ gap (V2) or Matbench gap (V1); `H5_ratio_…` is p̂_L/p̂_exp with p̂_L re-estimated in each resample (A-25). The 49 experimental crystals are the same jids in both implementations, their ε_exp agree to 3 × 10⁻¹², and their 15 Matbench gaps are identical. Per entry, the reduced formula (clustering key) and anion family agree for all 4,468 P_all entries, y agrees exactly and u to 5 × 10⁻⁹. The independent family counts equal the pipeline's (oxide 1,158; mixed-anion 778; chalcogenide 674; other 661; pnictide 550; fluoride 346; Cl/Br/I halide 301).

### 2.1 The one mismatch, explained from the code
The protocol (§6.4) lists the anisotropy suffixes "-alpha/-beta/-gamma/-x/-y/-z". The refractiveindex.info catalogue writes them with Greek letters (-α/-β/-γ) on 66 main-shelf pages. `src/pennresp/rii.py` (`ANISO`) has recognised the Greek forms since v1.0, so the pipeline averages MoO3 (Lajaunie-α/β/γ), BaGa4S7 (Badikov and Kato) and GeS2 (Slavich) as biaxial crystals (mean of three components). Read literally, the protocol would treat those pages as three isotropic pages and take their median: ε_exp changes by 0.171 (MoO3), 0.322 (GeS2) and 0.005 (BaGa4S7), and p̂_exp becomes 1.698 (independent CI 1.468–1.951) instead of 1.706. With the Greek suffixes accepted, the independent code reproduces the pipeline exactly. The pipeline's reading is the physically intended one; the behaviour was undocumented and is now recorded as A-27. The H5 decision is the same under either reading.

### 2.2 Plasma constant
With the literal frozen constant 37.1324 the independent code reproduces the v1.1 numbers; with the CODATA value it reproduces v1.2. Effect on the main estimands: p̂_L 2.521601 → 2.521623; p_L − p_F,A −0.207545 → −0.207547; δ and ρ(r, b) do not depend on the constant.

## 3. Code audit
Programmatic checks: `scripts/verify/code_audit_checks.py` → `results/raw/verify_20261201T022701Z/code_audit_checks.json`.

| # | Item | Finding | Severity | Action |
|---|---|---|---|---|
| 1 | Valence table (convention A) vs MATHEMATICAL_FORMULATION Table 1 | All 64 elements identical (parsed from the frozen file itself); convention B = A + 10 for exactly the 19 filled-d elements listed in the text | none | — |
| 2 | Plasma constant | 37.1324 in the frozen text and code; ħ√(n e²/(ε₀ m_e)) gives 37.132766 with CODATA 2018 and 2022 (relative error −9.85 × 10⁻⁶). Si check 16.5962 → 16.5963 eV | low (17 reported values change at the third decimal; max change 2.3 × 10⁻⁴; no decision) | **fixed (A-26)**, test added, pipeline rerun |
| 3 | E_P, u, y definitions; ε̄ = trace/3; V = \|det L\| | match the formulation; per-entry agreement with the independent code (above) | none | — |
| 4 | Clustering by reduced formula | gcd-reduced element counts; identical cluster labels for all 4,468 entries | none | — |
| 5 | H5 ratio p̂_L/p̂_exp bootstrap | p̂_L held fixed in every resample, so the ratio CI ignored the numerator's uncertainty (inconsistent with A-05) | low (descriptive; CI 1.278–1.724 → 1.266–1.730) | **fixed (A-25)**, test added, pipeline rerun |
| 6 | Bootstrap p-values | (1 + #resamples on the null side)/(B + 1), two-sided = 2 × min; matches A-06. Several reported p-values sit at the floor 1/4,001 = 0.00025 (H5, two-sided H2 0.0005) and should be written as bounds (p < 0.001), as a reviewer noted. Percentile p-values without null-imposed resampling are approximate (already disclosed in A-06) | low (reporting) | none (manuscript wording) |
| 7 | Holm | step-down with monotone running maximum; verified against a brute-force reference on 200 random p-vectors; reported Holm values 0.0015 (H2), 1.0 (H3), 1.0 (H4), 0.0010 (H5) are correct | none | — |
| 8 | WDD extrapolation | recovers a Wemple–DiDomenico single oscillator exactly (ε = 4.3333, R² = 1); window [max(0.5, page min), min(0.6 E_ref, 3.1, page max)], ≥ 0.4 eV, 20 points, R² ≥ 0.98, b > 0 all as specified; formula types 1–9 re-implemented independently, 110 ok pages identical | none | — |
| 9 | Experimental matching rules | divider/page/comment exclusions, temperature window, C = diamond only, keyword → space group, lowest formation energy, v1.1 fixes A-18–A-20: identical eligible set (225 matched pages; ok 110, R² 59, window 53, other 3) | none | — |
| 10 | Greek anisotropy suffixes | undocumented extension of protocol §6.4 (see §2.1) | low (documentation; p̂_exp 1.706 vs 1.698 literal) | documented (A-27) |
| 11 | Literal substring rules | "thin" would also match "within": no page is excluded only for that reason. CONDITIONS key typos (`temperatute` on two gas pages, `temerature` on KNbO3 Umemura-alpha at 295 K) do not affect any matched page | none | — |
| 12 | Inclusion filters I1–I8 and placebo (I7 added, A-03) | identical counts at every step (93,902 → 18,504 → 16,091 → 13,280 → 10,704 → 4,763 → 4,560 → 4,545 → 4,468; 119 with Δ < 0; 84 → 82 placebo) | none | — |
| 13 | Set iteration in biaxial averaging | last-bit (≤ 9 × 10⁻¹⁶) run-to-run differences in ε_exp | negligible | documented (A-27) |
| 14 | `pct_ci` drops non-finite draws silently | 0 draws dropped for p̂_exp,V1 in the primary H5 bootstrap (the only primary statistic that can be undefined); not checked for the exploratory variants | negligible | — |
| 15 | S7 local-field check | `dfpt_piezo_max_dielectric_electronic` is, by its name, a maximum over tensor components, compared with the IPA trace/3; for anisotropic crystals the ratio ε_DFPT/ε̄_O is biased upward. Frozen protocol choice | low (interpretation of S7 only) | none; flag in Methods |
| 16 | Legacy stdlib check `scripts/audit/independent_check.py` | hard-coded 37.1324 | low | updated with A-26; `results/tables/independent_check.csv` regenerated (all agree) |

No issue changes a hypothesis decision, a Holm-adjusted p-value or a calibrated band.

## 4. Files
- `scripts/verify/independent_check.py`, `scripts/verify/compare_independent.py`, `scripts/verify/code_audit_checks.py`
- `results/raw/verify_20261201T022701Z/` (independent values, comparison, per-entry tables, experimental-match comparison, audit JSON)
- Bug fixes: `src/pennresp/analysis.py` (A-25), `src/pennresp/constants.py` (A-26), tests in `tests/test_formulas.py`; reruns listed in `results/PRIMARY_RUN.json`; changed values in `results/tables/v1_2_changed_key_numbers.csv`.

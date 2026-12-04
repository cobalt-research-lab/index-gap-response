# Amendment A-38: expanded experimental set (post-review, new analyses)

Status: **frozen before any result was computed** (UTC time and SHA-256 of this file in `research/FREEZE_HASHES_A38.txt`).
Timing class: **post-review, new analyses**. Everything here is separate from the frozen H5 (49 crystals, `results/raw/run_20261201T022312Z/06_experimental_h5/h5.json`), which stays the confirmatory experimental result of protocol v1.0 with amendments A-01…A-35. Nothing in A-38 can change the H5 decision. `research/AMENDMENTS.md` is not edited; this file is the record of A-38.

Author: AI agent (delegated revision task). No human scientific review of this plan has taken place.

## 0. What had been seen before this plan was written (forking-path disclosure)

- The agent had read the frozen protocol, SAP, AMENDMENTS A-01…A-35 and `results/key_numbers.json`, so it knew the H5 numbers (p̂_exp = 1.706 on 49 crystals; p̂_eff(MBJ) on the same crystals 1.959), the baseline MdARE values (B2 raw MBJ 3.44 %, B4 4.99 %, B3 6.45 %, B1 12.01 %), and the descriptions of the post-hoc exploratory analyses E1 (polymorph overrides) and E2 (1.0 eV window floor) in A-22/A-23.
- Source inspection done before freezing (no statistic relating ε to gaps, to DFT values or to any hypothesis was computed):
  - Shannon et al. 2017 deposit: column layout, 2,946 rows with ⟨n_D⟩; 253 rows (126 reduced formulas) whose *measured* formula reduces to a formula present in P_all; 84 further rows where only the *ideal* formula is in P_all.
  - For those rows, the ratio of JARVIS volume per formula unit to Shannon's measured molar volume V_m for every P_all candidate (a polymorph-matching diagnostic). This showed that volume alone often cannot separate polymorphs (many hypothetical JARVIS polymorphs lie within 2 % of the measured volume), and that for some formulas the observed polymorph is absent from P_all (no candidate within 10 %).
  - Nezamabadi et al. 2025 Tables 1–4: layout only.
  - Wikidata mineral space groups: downloaded and spot-checked; **rejected** (it gives calcite and aragonite the same space group R-3c and sphalerite the same group as wurtzite, contradicting both internal consistency and the frozen polymorph-keyword list of protocol §6.3). Not used for matching.
- The RII single-wavelength fallback (§2, route R2) exists because A-23 had shown that wide-gap crystals fail the WDD R² criterion. This rule is therefore informed by an earlier result; it is declared here, before any A-38 number, and its effect is reported separately (sensitivity set S_noR2).

## 1. Sources (each with licence / reuse terms)

| ID | Source | File(s) | Size | Licence / reuse | Use |
|---|---|---|---|---|---|
| RII | refractiveindex.info database, commit e6d15e364f70de1cad8a96a20f75689f2fba8b21 (same tarball as the frozen arm) | `data/raw/refractiveindex_info/rii-db-…tar.gz` | 12.6 MB | CC0 1.0 | n(λ) dispersion (route R1) and n at 589.3 nm (route R2) |
| SH17 | Shannon, Lafuente, Shannon, Downs, Fischer (2017) Am. Mineral. 102, 1906, doi 10.2138/am-2017-6144; deposit AM-17-96144 | `data/raw/expt2_sources/shannon2017/AM-17-96144.zip` → `6144Table.xlsx`, `6144TableNotes.pdf` | 750,940 B zip | MSA deposit item; REVISION_FEASIBILITY.md records the MSA statement that pure datasets are not copyrightable (not re-verified in this session: msaweb pages not reachable; individual measured values are facts). Cite the paper. Raw file kept locally for reproducibility, re-fetch script provided. | n_x, n_y, n_z, ⟨n_D⟩ at 589.3 nm; measured and ideal formulas; molar volume V_m |
| NZ25 | Nezamabadi et al. (2025) Eur. J. Mineral. 37, 889, doi 10.5194/ejm-37-889-2025, Tables 2 and 3 (xlsx) | `data/raw/expt2_sources/nezamabadi2025/ejm-37-889-2025-t0{1..4}.xlsx` | ≈ 35 kB | CC BY 4.0 | mean n at 589.3 nm (per article abstract) and V_m of iodides, bromides, Ag compounds |
| MB | Matbench expt_gap v0.1 (Zhuo et al. 2018) | `data/raw/matbench_expt_gap/matbench_expt_gap.json.gz` (unchanged) | 37 kB | MIT | experimental gaps by composition |
| JV | JARVIS-DFT 3D via the primary run's derived table `results/raw/run_20261201T022312Z/01_build/analysis_table.csv.gz` (P_all flags, ε̄_O, ε̄_M, gaps, V, nat, spg, E_form, icsd) | — | — | CC BY 4.0 | matching universe = P_all (4,468 entries) |

Considered and not used: Shannon et al. 2002 JPCRD 31, 931 (n∞ and Sellmeier E₀/E_d; subscription only, no open copy found — the NIST reprint URL pattern returns 404); Shannon & Fischer 2016 (subset of SH17); Zhao & Cole 2022 (27.6 MB > 20 MB limit, low specificity; not downloaded); Li 1976/1980 JPCRD reprints (≈ 10 MB PDFs, dispersion formulas largely already on RII, would need manual transcription); Petousis 2016, Nakano & Sakai 2018, Madelung/Landolt–Börnstein, Palik, CRC (format unverified or subscription; would need transcription). No download over 20 MB is made; any such need stops the task and is reported.

Every ε∞ value carries a row reference: RII `book/page`; SH17 Excel row number; NZ25 table and Excel row number.

## 2. Conversion to ε∞ (electronic, long-wavelength, below the gap and above phonons)

**Route R1 — dispersion with WDD (as the existing arm).** RII pages screened with the frozen protocol §6.1–6.2 rules plus the v1.1 integrity fixes (A-18, A-19, A-20 and A-27 Greek suffixes) — i.e. `pennresp.experimental.page_table(…, v11=True)` unchanged. Extraction with `pennresp.rii.extract_eps` unchanged: window [max(0.5 eV, page min), min(0.6·E_ref, 3.1 eV, page max)], E_ref = MBJ gap of the matched entry, ≥ 0.4 eV wide, R² ≥ 0.98, b > 0, ε = 1 + 1/a. Anisotropy: uniaxial (2ε_o + ε_e)/3, biaxial mean of three, unpaired anisotropic pages dropped (as `match_and_extract`).

**Route R2 — single wavelength n_D (589.3 nm) with a single-oscillator dispersion correction.**
- Isotropic-equivalent value at 589.3 nm: ε_D = (n_x² + n_y² + n_z²)/3 (SH17; equals (2ε_o + ε_e)/3 for uniaxial and the mean of three for biaxial). If only a mean index is given (NZ25, SH17 rows with blank n_x..n_z), ε_D = ⟨n⟩² (flag `mean_n_only`). RII route-R2 pages: ε_D = n(589.3 nm)², evaluated from the page's formula or by linear interpolation of tabulated n (589.3 nm must lie inside the page's range); anisotropic RII pages combined as in R1.
- Correction (single oscillator, WDD form n² − 1 = E_d E₀/(E₀² − E²)): **ε∞ − 1 = (ε_D − 1)·f, f = 1 − (E_D/E₀)²**, E_D = hc/589.3 nm = 2.10393 eV.
- E₀ = r·E_g,ref, with E_g,ref = Matbench experimental gap of the reduced formula if > 0, else the MBJ gap of the matched entry (flag `Eg_ref_source`).
- **Calibration of r (one number, fixed before any A-38 analysis statistic):** from route-R1 materials whose RII pages also cover 589.3 nm, each eligible unit gives ρ_i = (ε∞,WDD − 1)/(ε_D − 1); for ρ_i < 1, r_i = E_D / (E_g,ref,i·√(1 − ρ_i)); r = median over materials (median of units within a material first). Validation reported: leave-one-formula-out prediction error of ε∞ − 1 on the calibration materials (median absolute relative error). If fewer than 10 calibration materials exist, r is set from all R1 materials by the identical formula using the WDD E₀ instead (r_i = E₀,WDD/E_g,ref) — documented in the log.
- Quality by size of the correction: f ≥ 0.85 → eligible for tier Q2; 0.70 ≤ f < 0.85 → tier Q3 (flagged); f < 0.70 → excluded (`correction_too_large`).
- Sensitivity: (i) no correction (f = 1); (ii) r at the 25th and 75th percentile of the r_i.

## 3. Matching to JARVIS (P_all only; one value per crystal)

Formula: reduced formula of the specimen. SH17 uses the **measured** formula (column A): charge tags (Fe2+, Mn3+…) and "Alt" are removed, "·nH₂O" groups are added, brackets normalised. A row whose measured formula reduces exactly to a P_all formula is *stoichiometric*. A row whose ideal formula (column B) is in P_all and whose measured composition differs from it by ≤ 2 % of atoms (half the L1 distance between atom-fraction vectors ≤ 0.02) is *near-stoichiometric* (tier Q3 only); larger deviations are excluded. NZ25 compound strings are parsed the same way (trailing lower-case footnote letters removed).

Polymorph assignment, applied in order to the P_all candidates of that formula:
1. **Keyword** (frozen protocol §6.3 list, unchanged) on name + notes (SH17 columns C and F; NZ25 compound string; RII as in the frozen arm). Conflicting keywords → drop.
2. **Optical class** (SH17 with all three of n_x, n_y, n_z given; RII anisotropic pairs): all three equal → cubic (spg 195–230); exactly two equal (or RII o/e pair) → uniaxial (spg 75–194); all different (or RII biaxial triple) → biaxial (spg 1–74). Equality is as printed in the source.
3. **ICSD preference:** if any remaining candidate has a non-empty JARVIS `icsd` field, keep only those.
4. **Volume** (SH17 and NZ25, which give the measured V_m per formula unit): v_k = ln(V_J,k·a_fu/(nat_k·V_m)), a_fu = atoms per specimen formula unit. Candidates with |v_k| ≤ 0.07 are compatible. None compatible → `observed_polymorph_absent` (excluded). Exactly one compatible, or best |v| smaller than the second best by ≥ 0.02 → assigned (**P-resolved**).
5. **Insensitivity:** if several candidates remain (after step 4 where V_m exists, after step 3 otherwise) and their ε̄_O and ε̄_M each vary by ≤ 5 % (max/min − 1), the candidate with best |v| (or, without V_m, lowest `formation_energy_peratom`) is taken (**P-insensitive**). Otherwise the lowest-|v| / lowest-E_form candidate is taken and flagged **P-ambiguous** (tier Q3 only).
A single remaining candidate after steps 1–3 is P-resolved (RII pages, which have no V_m) — when V_m exists it must still pass step 4.

**Aggregation:** units (RII page or page pair; SH17 row; NZ25 row) → matched jid. Per jid, the value comes from the best tier present: median over Q1 units if any, else median over Q2 units, else median over Q3 units. Spread (max − min) and unit counts recorded. Cross-tier agreement (Q1 vs Q2 for jids with both) is reported as a check, not used.

## 4. Quality tiers (per crystal)

- **Q1 dispersion:** route R1, polymorph P-resolved or P-insensitive.
- **Q2 single wavelength:** route R2 (SH17 stoichiometric, NZ25, RII fallback), f ≥ 0.85, polymorph P-resolved or P-insensitive.
- **Q3 flagged:** any of P-ambiguous, near-stoichiometric specimen, 0.70 ≤ f < 0.85.

Analysis sets: **S_primary = Q1 ∪ Q2** (decision set). Sensitivity (descriptive only): S_Q1 (Q1 only); S_all (Q1 ∪ Q2 ∪ Q3); S_uncorr (S_primary with f = 1 for Q2 values); S_r25 / S_r75; S_noR2 (S_primary without RII route-R2 values); S_new (S_primary minus the 49 jids of the frozen H5 set); S_H5overlap (the frozen 49 jids, as re-derived here).

## 5. Analyses (all post-review, new; reported separately from H5)

Common: y_exp = ln[(ε̄_O − 1)/(ε∞,exp − 1)], u = ln(1 + Δ/E_P) (V2, E_ref = MBJ gap), u_V1 = ln(1 + (E_g,Matbench − E_g,O)/E_P). Through-origin OLS as Eq. (1). CIs: cluster bootstrap by reduced formula, 4,000 resamples, percentile 95 %, `numpy.random.default_rng([20261130, crc32(name)])` (`pennresp.stats.rng_for`). All contrasts within one analysis use the same resamples (paired).

**(a) Exponent.** p̂_exp (V2; V1 descriptive) and p̂_eff = slope of y on u (OPT→MBJ) on the *same* crystals; contrast D_a = p̂_eff − p̂_exp. For continuity, `pennresp.analysis.h5` is also run unchanged on S_primary (p_all − p_exp with joint P_all resampling, ratio p̂_L/p̂_exp). Band relation of the p̂_exp CI to the calibrated bands (`results/calibrated_bands.json`).

**(b) Experimental cross-material Moss slope.** OLS with intercept of ln(ε∞,exp − 1) on ln E_g. Gap tiers: b1 = Matbench experimental gap > 0 (primary); b2 = all crystals, experimental gap where available else MBJ gap (flagged). Computed slopes on the same crystals: β_OPT (ln(ε̄_O − 1) on ln E_g,O) and β_MBJ (ln(ε̄_M − 1) on ln E_g,M); also β_exp with the MBJ gap for all crystals. Contrasts: β_exp − β_OPT and β_exp − β_MBJ (paired). The P_all β_B = −0.926 (frozen H2) is quoted for reference only.

**(c) Best predictor of measured ε∞.** MdARE of n (|n_pred − n_exp|/n_exp) for B1 raw OPT, B2 raw MBJ, B3 Penn-rescaled OPT with p = p̂_L = 2.5216 (frozen H1 point estimate) and E_ref = MBJ gap; B4 (p = 2), B5 (p = 1), B6 Moss 95 eV reported as in SAP §5 (`pennresp.analysis.baselines`, unchanged). The three-way question uses B1, B2, B3; paired-bootstrap CIs of all pairwise differences.

**(d) Light elements.** Split S_primary by `is_light` (all elements in the P_L set). In each subset: p̂_exp, p̂_eff, D_a, MdARE of B1–B3, β_exp (b2 gaps). Contrasts light − non-light with a bootstrap that resamples formulas within each subset (stratified). If the light subset has < 15 formulas, (d) is descriptive only.

## 6. Decision rules and allowed claims

Holm–Bonferroni across the four principal contrasts (bootstrap p-values, A-06 style): (a) D_a > 0 (one-sided); (b) β_exp(b1) − β_MBJ ≠ 0 (two-sided); (c) MdARE(best of B1–B3) − MdARE(second best) ≠ 0 (two-sided); (d) D_a,light − D_a,non-light ≠ 0 (two-sided).

- (a) "Experimental exponent below the OPT→MBJ exponent on the same crystals" if the 95 % CI of D_a > 0 and Holm p < 0.05; "meaningfully below" additionally if D_a ≥ 0.3. If the CI includes 0: "little credible evidence of a difference". p̂_exp band statement: "consistent with L1" if its CI overlaps the calibrated L1 band and lies below L2; "between L1 and L2" if it overlaps neither; "consistent with L2" if it overlaps L2 and not L1.
- (b) "Experimental cross-material slope differs from level X" if the 95 % CI of β_exp − β_X excludes 0 and |β_exp − β_X| ≥ 0.15; "equivalent to level X" only if the 90 % CI lies within ±0.15; otherwise "inconclusive".
- (c) Predictor k is "best" if it has the lowest MdARE and the 95 % CI of its paired difference with each other B1–B3 predictor lies below 0 with |difference| ≥ 1 percentage point; otherwise "best point estimate, not distinguishable from j".
- (d) "Light-element crystals behave differently" only if the 95 % CI of the light − non-light difference of D_a excludes 0, |difference| ≥ 0.3, and Holm p < 0.05; MdARE differences are reported with the 1 pp rule, descriptively.
- Allowed claims: A-38 results may be described as "a post-review expansion of the experimental arm" and may support, qualify or contradict the H5 reading; they may not be described as confirmatory or pre-registered, and they do not alter the frozen H5 decision. Sensitivity sets are descriptive; a conclusion that holds in S_primary but reverses in S_Q1 or S_uncorr must be reported as fragile.
- Any change after the first A-38 result is computed is a new amendment marked post hoc.

## 7. Outputs

Scripts: `scripts/expt2/` (fetch, build, analyse, figures). Results: `results/revision/experiment/` (CSV/JSON per step, figures drawn from CSVs, `LOG.md` with every number and its file). Progress: `review/progress.d/experiment.json`. Compute: ≤ 2 CPU cores (BLAS/OpenMP threads set to 1–2), no DFT.

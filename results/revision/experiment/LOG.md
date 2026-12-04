# LOG — A-38 experimental set expansion (post-review, new analyses)

Every number below is copied from the result file given in square brackets. Paths are relative to `commsmat-research/`. Abbreviations: **BUILD** = `results/revision/experiment/build` (primary, with A-38a); **BUILD0** = `results/revision/experiment/build_asfrozen` (A-38 as written, implementation corrections only); **AN** = `results/revision/experiment/analysis`. Numbers are rounded to 3 decimals; full precision is in the files. "CI" = 95 % percentile interval from 4,000 cluster-bootstrap resamples by reduced formula (`rng_for("A38_<set>")`, seed 20261130). These analyses are **new, post-review and not confirmatory**. The frozen H5 (49 crystals, p̂_exp = 1.706, CI 1.463–1.974; `results/key_numbers.json`) is unchanged and stays the confirmatory result. Executed 2026-12-01 by an AI agent; **no human scientific review**.

## A. Plan and timing
- Plan: `research/AMENDMENT_A38_experimental_expansion.md`, frozen **2026-12-01T07:26:33Z**, SHA-256 `1a23ae35beee30a6048a90e726283e245d723abfa2a4d4379d703810d5d80b16` [research/FREEZE_HASHES_A38.txt]. Written before any A-38 result.
- Addendum: `research/AMENDMENT_A38a_matching_addendum.md`, frozen 2026-12-01T07:30:49Z, SHA-256 `842ab3aa0008cee3600192478e1081a885bb9d90c9b418f984b5a4746e0690d1`. Made **after the freeze and after a dry run of the matching step, before any result**. It contains two implementation corrections: (1) the ICSD flag was read as always true; (2) the parser now accepts "-alpha"-type tags. It also adds two matching rules: (3) a ground-state check of 25 meV/atom against the full JARVIS database; (4) cross-source volume resolution. Rule 3 was prompted by the dry run, which assigned CsCl-type NaCl, KF and RbF.
- S_asfrozen (the A-38 rules with corrections 1–2 only) is reported next to every primary number.
- One implementation fix made during the analysis (no effect on any estimate): in `scripts/expt2/analyse.py`, light-subset CIs that have fewer than 10 finite bootstrap values return NaN instead of raising an error. This affects only S_Q1, which has 2 light crystals.

## B. Sources [research/FREEZE_HASHES_A38.txt; data/raw/expt2_sources/README.md]
| Source | File | Licence | SHA-256 |
|---|---|---|---|
| Shannon et al. 2017, Am. Mineral. 102, 1906 (doi 10.2138/am-2017-6144), MSA deposit AM-17-96144 | zip 750,940 B → 6144Table.xlsx (2,946 rows with ⟨n_D⟩, 589.3 nm) | MSA deposit; "pure datasets not copyrightable" as recorded in review/REVISION_FEASIBILITY.md (could not be re-verified: the msaweb pages were unreachable); cite | zip 3943486f…101e; xlsx 3bb85431…67d4 |
| Nezamabadi et al. 2025, Eur. J. Mineral. 37, 889 (doi 10.5194/ejm-37-889-2025), Tables 2–3 | xlsx, 59 rows with n | CC BY 4.0 | t02 e4069258…b2; t03 f40f1296…a7 |
| refractiveindex.info, commit e6d15e3 (same as the frozen arm) | tarball 12.6 MB | CC0 | fcfe11b5…5c3d |
| Matbench expt_gap v0.1 | 37 kB | MIT | 783e7d14…75b2 |
| JARVIS-DFT 3D (P_all from `results/raw/run_20261201T022312Z/01_build/analysis_table.csv.gz`; the full 93,902 entries only for the ground-state check, `BUILD/jarvis_all_entries.csv.gz`) | — | CC BY 4.0 | table d300533b…f53 |

Not used:
- Shannon et al. 2002 JPCRD: no open copy; the NIST reprint URL returns 404.
- Zhao & Cole 2022: 27.6 MB, over the 20 MB limit, so not downloaded.
- Wikidata mineral space groups: downloaded and inspected but rejected as inconsistent (A-38 §0).
- Li JPCRD, Petousis, Nakano and handbooks: would need manual transcription.

No download exceeded 20 MB. Re-fetch: `sh scripts/expt2/fetch_sources.sh`.

## C. Conversion n_D → ε∞ [BUILD/calibration.json, BUILD/calibration_loo.csv, BUILD/calibration_materials.csv]
- ε∞ − 1 = (ε_D − 1)·f, with f = 1 − (E_D/(r·E_g,ref))² and E_D = 2.104 eV. E_g,ref is the Matbench gap where it exists, otherwise the MBJ gap.
- r = **1.880** (IQR 1.447–2.193). It comes from 22 refractiveindex.info materials (22 formulas) that have both a WDD fit and n at 589.3 nm.
- Leave-one-formula-out check on those materials, error in ε−1:

  | | median \|relative error\| | median signed error |
  |---|---|---|
  | Corrected | **3.37 %** | +0.14 % |
  | Uncorrected n_D² | 10.98 % | +10.98 % |

- As-frozen build [BUILD0/calibration.json]: r = 1.880, 24 materials, leave-one-out error 2.17 % (uncorrected 9.71 %).

## D. Matching flow (primary, A-38a) [BUILD/match_flow.json]

**refractiveindex.info**
- 1,158 main-shelf pages; 488 pass the frozen v1.1 screen.
- Page matching: formula not in P_all 260; matched 215; optical class absent from P_all 10 (including LiIO3 and GeS2 from the 49); keyword space group absent 3.
- Polymorph status of the 215 matched pages: P-resolved 107, P-insensitive 41, P-ambiguous 67.
- WDD extraction per page: ok 103, R² < 0.98 59, window < 0.4 eV 50, other 3.
- 155 measurement units. R1 status: ok 66, window too narrow 39, R² failed 21, a component failed 24, unpaired 2, other 3.

**Shannon 2017**
- 2,946 rows. Formula in P_all 307 (259 stoichiometric, 48 near-stoichiometric); formula not in P_all 2,598; non-stoichiometric 32; parse failures 9.
- Of the 307 in P_all: matched 211; optical class absent 46; keyword space group absent 26; observed polymorph absent by volume 24.
- Polymorph status of the 211 matched: P-resolved 162, P-insensitive 38, P-ambiguous 11.

**Nezamabadi 2025**
- 59 rows: 35 with a formula in P_all, of which 32 matched and 3 had the observed polymorph absent.
- Polymorph status of the 32 matched: P-resolved 24, P-insensitive 5, P-ambiguous 3.

**Units by tier**

| Source and route | Q1 | Q2 | Q3 | Excluded (f < 0.70) |
|---|---|---|---|---|
| RII R1 | 43 | — | 23 | — |
| RII R2 fallback | — | 36 | 63 | 14 |
| SH17 | — | 160 | 49 | 2 |
| NZ25 | — | 22 | 9 | 1 |

**Crystals (one per JARVIS jid)** [BUILD/crystals_A38.csv]

| Tier | Crystals | Formulas |
|---|---|---|
| Q1 dispersion | **29** | 29 |
| Q2 single wavelength | **92** | 81 |
| Q3 flagged | 46 | 42 |

- **S_primary = 121 crystals / 109 formulas** (50 light-element crystals, 43 light formulas; 24 with a Matbench gap).
- S_all = 167 / 148. S_asfrozen = 131 / 119 (Q1 31, Q2 100, Q3 37) [BUILD0/match_flow.json].

**Overlap with the frozen 49** [BUILD/overlap_with_H5_49.csv]
- Same jid in S_primary: 27. Same jid in Q3: 13. Not found with the same jid: 9.
- The 9 not found:
  - reassigned to another polymorph: CdSe (now spg 186), NaI (225), LiI (225/186), TiO2 (141/61/136), BN (186), Sc2O3 (12), AlAs;
  - lost to the optical-class rule: LiIO3, GeS2.
- All 27 Q1 values of the same jid are identical to the frozen arm's ε_exp.
- S_new (S_primary without the 49 jids) has 94 crystals / 83 formulas. S_H5overlap has 40.

## E. Results by analysis [AN/results_by_set.csv; AN/summary.json; AN/light_vs_nonlight.csv; AN/h5_continuity.json]

### (a) Exponent
| Set | n (formulas) | p̂_exp (OPT→expt, V2) | p̂_eff (OPT→MBJ, same crystals) | D_a = p̂_eff − p̂_exp |
|---|---|---|---|---|
| **S_primary** | 121 (109) | **1.785 (1.637–1.954)** | **2.532 (2.322–2.771)** | **0.747 (0.544–0.970)** |
| S_asfrozen | 131 (119) | 1.801 (1.650–1.963) | 2.516 (2.315–2.745) | 0.716 (0.518–0.932) |
| S_Q1 | 29 (29) | 1.726 (1.477–2.009) | 2.175 (1.875–2.489) | 0.450 (0.313–0.588) |
| S_all | 167 (148) | 1.800 (1.665–1.956) | 2.478 (2.281–2.682) | 0.678 (0.489–0.879) |
| S_uncorr | 121 | 1.603 (1.461–1.760) | 2.532 (2.302–2.780) | 0.929 (0.715–1.178) |
| S_r25 / S_r75 | 121 | 1.918 (1.750–2.110) / 1.736 (1.585–1.894) | 2.532 | 0.614 (0.406–0.860) / 0.796 (0.597–1.036) |
| S_noR2 | 118 (106) | 1.778 (1.627–1.942) | 2.528 (2.310–2.775) | 0.750 (0.551–0.980) |
| S_new | 94 (83) | 1.849 (1.663–2.046) | 2.801 (2.540–3.092) | 0.952 (0.649–1.299) |
| S_H5overlap | 40 (40) | 1.717 (1.511–1.959) | 2.048 (1.820–2.303) | 0.331 (0.205–0.451) |

- V1 (Matbench gap as E_ref), S_primary, n = 24: p̂_exp = 1.157 (0.804–1.517).
- H5 continuity (`pennresp.analysis.h5` unchanged, S_primary):
  - p̂_all − p̂_exp = 0.853 (0.676–1.021), one-sided p = 0.00025;
  - ratio p̂_L/p̂_exp = 1.412 (1.272–1.571);
  - p̂_all = 2.638.
- Decision (A-38 §6):
  - D_a > 0: Holm p = 0.0010, so the experimental exponent is **meaningfully below** the OPT→MBJ exponent on the same crystals (D_a ≥ 0.3).
  - p̂_exp CI vs the calibrated bands: above L1 (0.965–1.328) and below L2 (2.030–2.556), so **between L1 and L2**.

### (b) Cross-material Moss slope, ln(ε−1) on ln E_g (with intercept)
Tier b1 uses the Matbench experimental gap (n = 24 crystals); tier b2 uses all 121 crystals, with the experimental gap where available and the MBJ gap otherwise.

| Slope (S_primary) | b1 | b2 |
|---|---|---|
| β_exp | **−1.162 (−1.577 to −0.800)** | −1.006 (−1.134 to −0.868) |
| β_OPT (same crystals) | −0.688 (−1.036 to −0.399) | −0.752 (−0.876 to −0.649) |
| β_MBJ (same crystals) | −1.027 (−1.220 to −0.770) | −1.076 (−1.175 to −0.958) |
| β_exp − β_OPT | **−0.473 (−0.864 to −0.145)** | −0.254 (−0.339 to −0.152) |
| β_exp − β_MBJ | **−0.135 (−0.497 to 0.107)**; 90 % CI −0.441 to 0.069 | 0.070 (0.001 to 0.138); 90 % CI 0.012 to 0.126 |

- β_exp against the MBJ gap for all crystals: −0.970 (−1.073 to −0.845).
- Reference: frozen P_all β_B (MBJ) = −0.926.
- Decision:
  - The experimental slope **differs from the OPT level** (b1 and b2).
  - Against the MBJ level it is **inconclusive** in b1 (Holm p = 0.598) and **equivalent** in b2 (90 % CI within ±0.15).
- S_asfrozen, b1: β_exp −1.239, β_exp − β_MBJ −0.137 (−0.350 to 0.048).

### (c) Predictor of measured ε∞: MdARE of n, in %
| Predictor | S_primary | S_asfrozen | S_Q1 |
|---|---|---|---|
| B1 raw OPT | 7.679 (7.114–9.162) | 7.873 | 13.079 |
| B2 raw MBJ | 4.469 (3.791–5.005) | 4.469 | **3.921** |
| B3 Penn-rescaled, p̂_L = 2.522 | **4.105 (3.788–4.811)** | 4.056 | 6.820 |
| B4 Penn p = 2 (secondary) | 2.645 (2.377–3.305) | 2.645 | 3.868 |
| B5 Penn p = 1 (secondary) | 2.659 (2.174–4.122) | 2.777 | 5.253 |
| B6 Moss 95 eV | 18.175 | 18.206 | 12.599 |

- Paired differences, S_primary:
  - B1 − B2 = 3.210 (2.191–4.844);
  - B1 − B3 = 3.574 (2.791–4.954);
  - B2 − B3 = 0.364 (−0.536 to 0.987);
  - B4 − B2 = −1.824 (−2.409 to −0.891) (descriptive; B4 is not in the frozen three-way comparison).
- Decision: **B3 has the lowest MdARE among B1–B3 but cannot be distinguished from B2** (Holm p = 0.598). Raw OPT is clearly worst.
- In S_Q1 (29 dispersion-quality crystals) the ordering differs: B2 is lowest, and B2 − B3 = −2.899 (−4.209 to −0.877).
- Descriptive only: Penn rescaling with p = 2 (B4) has the lowest MdARE in S_primary, S_asfrozen, S_all and S_new.
- SAP-format table: [AN/baselines_sap_S_primary.csv].

### (d) Light-element crystals (S_primary: 50 light / 71 non-light crystals; 43 / 66 formulas)
| Statistic | Light | Non-light | Light − non-light |
|---|---|---|---|
| p̂_exp | **1.473 (1.350–1.619)** | 1.938 (1.715–2.183) | −0.466 (−0.750 to −0.197) |
| p̂_eff | 2.740 (2.481–3.053) | 2.431 (2.149–2.752) | 0.309 (−0.114 to 0.734) |
| D_a | **1.267 (0.972–1.601)** | 0.492 (0.265–0.745) | **0.775 (0.381–1.188)** |
| MdARE B1 / B2 / B3 (%) | 5.906 / 4.381 / 4.061 | 10.072 / 4.482 / 4.812 | B1: −4.166 (−7.001 to −2.786) |

- Decision: Holm p = 0.0015, so **light-element crystals behave differently**: their experimental exponent is lower and the OPT→experiment gap to MBJ is larger.
- Same pattern in S_asfrozen (D_a difference 0.627, 0.214–1.057) and S_all (0.749, 0.370–1.133).

## F. Figures (drawn from AN CSVs by `scripts/expt2/figures.py`) [results/revision/experiment/figures/]
- figA1_exponent_scatter: y vs u, experiment and MBJ.
- figA2_exponent_forest: p̂_exp and p̂_eff across all sets, with the L1/L2 bands.
- figB_moss_cross_section.
- figC_mdare_predictors.
- figD_light_vs_nonlight.
- figS1_nD_calibration.
- Each is saved as .png and .pdf.

## G. Caveats
- The Q2 values are single-wavelength values converted with one calibrated oscillator ratio. The direction of (a) holds without the correction: S_uncorr gives D_a = 0.929.
- Matbench gaps cover only 24 of the 121 crystals, so V1 and (b) tier b1 are imprecise.
- Matbench gaps are per composition, so different polymorphs share one gap.
- Polymorphs are resolved from data (keywords, optical class, ICSD tag, molar volume, ground-state check). There are no human checks.
- The 46 Q3 crystals are excluded from decisions.
- Shannon's minerals favour wide-gap oxides, so the non-light subset differs from the light subset in chemistry, not only in element mass.

## H. Reproduce
`sh scripts/expt2/fetch_sources.sh` (and `sh scripts/fetch_data.sh` for the large archives), then `sh scripts/expt2/run_all.sh`. The run uses one core and takes about 6 minutes.

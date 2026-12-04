# A-37 log: JARVIS frequency-dependent spectra (OptB88vdW and TB-mBJ)

Every number is copied from a result file named in square brackets. Paths are relative to `commsmat-research/`. **SUM** = `results/revision/spectra/summary.json`; **TAB** = `results/revision/spectra/LOG_tables.md` (a full machine-rendered table of SUM, plus transfer and disk totals); **PER** = `results/revision/spectra/per_entry.csv`; **SF** = `results/revision/spectra/shift_function.csv`; **VAL** = `results/revision/spectra/validation.csv`; **MAN** = `results/revision/spectra/manifest.csv`. CI means the 95% percentile interval from 4,000 cluster-bootstrap resamples by reduced formula. Numbers are rounded to 3 decimals. All analyses are **new analyses (A37-a…e)** frozen before results. They do not change the frozen H1–H5 decisions. Work was done by an AI agent with no human review.

## A. Identity and freeze
- Plan: `research/AMENDMENT_A37_spectra_plan.md`, frozen at **2026-12-01T07:23:55Z**, SHA-256 **dc63dd7b0d351be806a4a612ac2a7d5cf6081f773cfc17645d35c9b07a44575e** [`research/FREEZE_HASHES_A37.txt`]. The sample file was hashed at the same time (914756ed…0095). Plan and sample are set read-only.
- Timing: the plan was frozen before any sample zip was downloaded. The first sample download is logged at 07:24:33Z [MAN]. Before the freeze, the only things looked at were the index metadata, the frozen analysis table, and the 3 feasibility entries (none of which is in the sample).
- Scripts in `scripts/spectra/`:
  - `s01_index.py`: index → candidates;
  - `s02_sample.py 255 40`: draws the sample;
  - `s03_fetch.py`: resumable fetch and parse; it is also the re-fetch script;
  - `s04_analysis.py`: the analyses;
  - `s05_figures.py`: figures, drawn from the CSVs;
  - `s06_log_tables.py`: renders the number table TAB;
  - `progress.py`.
- Run with `.venv/bin/python -I`, OPENBLAS/OMP threads = 2.

## B. Data, transfer, disk
- **Source and candidates.** figshare JARVIS-DFT raw files (doi:10.6084/m9.figshare.13154159, CC BY 4.0), index file 25295732; index zip SHA-256 1867e580…a6e4 [`results/revision/spectra/candidates_meta.json`]. Entries with both an OPT-LOPTICS zip and a TBMBJ zip: P_L 642/861, placebo 62/82 [same file].
- **Sample** [`results/revision/spectra/sample.csv`, `sample_allocation.csv`]:
  - P_L: 255 entries (250 formulas), stratified by family × u quintile;
  - placebo: 40 entries (40 formulas), stratified by family × ε̄_O half;
  - seeded as described in the plan, §2.
- **Transfer** [TAB, MAN]: 890,948,509 bytes of zips plus the 5,998,743-byte index, for a total of **896,947,252 bytes (0.897 GB)**. The planned total was 0.895 GB and the hard cap 0.92 GB. There were 592 download rows: 589 ok and 3 failures (described next).
  - The largest single zip was 5.6 MB. One zip was on disk at a time; the scratch directory is empty.
  - vasprun.xml was streamed from each zip and never extracted.
- **Failure: JVASP-51015 (P_L), TB-mBJ zip.** The index has no MD5 for this file (empty field).
  - Three downloads gave identical bytes (SHA-256 d5cd961a…30f3) but "mismatched" an empty reference.
  - Under the literal plan rule the entry is excluded (V0) [MAN, VAL].
  - It is a missing index checksum, not a corrupt file.
- **Kept on disk:** 295 files in `results/revision/spectra/arrays/`, 26,930,571 bytes (**26.9 MB**) [TAB]. They hold 294 `.npz` files plus 1 `.failed` marker.
  - Each `.npz` contains float32 E, trace ε₁, trace ε₂ on the native 5,000-point grid, the float64 first-point components, and NELECT, NBANDS, volume and CSHIFT.
  - Other results come to under 3 MB. The raw JARVIS dft_3d zip at `data/raw/` was not touched.

## C. Validation (A37-e) [SUM.validation; VAL]
- **Exclusions:** 3 of 255 P_L entries and 2 of 40 placebo entries, leaving **252 P_L (247 formulas) and 38 placebo (38 formulas)** for analysis.

  | Entry | Population | Reason |
  |---|---|---|
  | JVASP-12825 | P_L | V2: Kramers–Kronig mismatch at the MBJ level, 1.22% |
  | JVASP-9169 | P_L | V2: KK mismatch at MBJ, 3.26% |
  | JVASP-51015 | P_L | V0: MD5 issue above |
  | JVASP-40493 | placebo | V2: KK mismatch at OPT 2.04% and MBJ 2.68% |
  | JVASP-70519 | placebo | V2: KK mismatch at OPT, 1.52% |

- **V1 (first-point ε₁(0) against dft_3d epsx/mepsx):** no entry exceeds 1% or even 0.1% at either level; the median relative difference is 0.000.
  - So, unlike the feasibility Si case, every sampled zip reproduces the release static tensor.
- **V2 (KK, among analysed entries):** median relative difference 3.1 × 10⁻⁵ (OPT) and 2.7 × 10⁻⁵ (MBJ); maximum 0.005 (OPT) and 0.007 (MBJ).
  - Entries above 0.1%: 11 (OPT) and 6 (MBJ).
- Every entry had a single `<dielectricfunction>` block.
- 10 MBJ spectra have min ε₂ below −10⁻³. This is reported only; no rule uses it.
- **y_spec against the paper's y:** median |difference| 1.8 × 10⁻⁵, maximum 0.010.
- **Representativeness** [SUM.representativeness]: sample medians against all-P_L medians are close on u, y, ε̄_O, E_g,O and Δ:

  | Variable | Sample | All P_L |
  |---|---|---|
  | u | 0.119 | 0.122 |
  | y | 0.323 | 0.339 |
  | ε̄_O | 3.105 | 3.209 |
  | E_g,O | 3.824 | 3.768 |
  | Δ | 1.675 | 1.625 |

  - p̂_eff (y on u through the origin) in the sample is **2.409 (CI 2.282–2.563)**, against the paper's 2.522 (2.411–2.644).

## D. A37-a f-sum test [SUM.A37a_fsum; fig `figures/fig_a37a_fsum.png`]
- **R = F_MBJ/F_OPT, P_L (n = 252)**:
  - median R = 1.000;
  - mean ln R = −0.006 (CI −0.012 to −0.0006);
  - median ln R = −0.0002 (CI −0.003 to 0.003);
  - 10–90% range of R: 0.956–1.032;
  - |ln R| ≤ 0.02 for 53.2% of entries, ≤ 0.05 for 88.1%.
- **Decision (frozen rule): inconclusive.** The CI of mean ln R lies inside ±0.02, but the share with |ln R| ≤ 0.05 is 88.1%, below the required 90%. Oscillator strength is conserved on average to better than 1.2%. About 12% of entries depart by more than 5%.
- **Placebo (n = 38):** median R = 0.987; mean ln R = −0.011 (CI −0.029 to 0.008); median ln R = −0.013 (CI −0.030 to −0.001); |ln R| ≤ 0.05 for 63.2%.
- **Against (π/2)(ħω_p)², P_L, OPT level:**
  - with the PAW NELECT reference: median S_PAW 0.714 (p10–p90 0.625–0.834); MBJ median 0.716;
  - with convention A: median S_A 1.027 (0.789–1.693).
  - Share of F below 30 eV: median 0.774 (OPT), 0.734 (MBJ).
- **Truncation claim allowed** by the frozen rule (median S_PAW < 0.90). The JARVIS spectra (NBANDS as run, finite grid) contain about 71% of the PAW-electron f-sum. Convention A happens to land near 1 because it omits the semicore electrons that VASP includes.
  - S_PAW rises with the band headroom NBANDS/(NELECT/2): Spearman ρ = 0.543 (CI 0.448–0.627). It falls with cell size: ρ = −0.216 (CI −0.338 to −0.083).
  - ln R does not depend on either: ρ = 0.009 with headroom and 0.028 with atom count, both CIs spanning 0. Truncation removes about the same share at both levels, so it barely biases R.

## E. A37-b per-entry c and re-estimated exponent [SUM.A37b_exponent; figs `fig_a37b_c.png`, `fig_a37b_exponent.png`; `b2_sse_curve.csv`; `ypred_grid.csv.gz`]
- **c from real spectra, P_L**, as median (p10–p90):

  | Spectrum | Window E_g–30 eV (primary) | Full grid |
  |---|---|---|
  | OPT | **1.286 (1.149–1.670)** | 1.574 (1.344–2.208) |
  | MBJ | 1.215 (1.109–1.494) | 1.439 (1.273–1.889) |

  - All of these lie above the synthetic PC2 calibration: median 1.122, c10–c90 1.065–1.228.
- **b1 (primary as specified): y on c_O·u through the origin.**
  - Window c: **p̂_c = 1.135 (CI 0.851–1.715)**. Rule: L1 inconclusive, L2 inconclusive, L3 excluded.
  - Full-grid c: 0.563 (0.398–1.265). Rule: L1 inconclusive, L2 and L3 excluded.
- **Post-hoc diagnostic (not in the plan; no decision).** Leverage of the five largest x = c·u terms in PER:
  - b1 is dominated by a few small-gap entries where the window c is extreme: K2O JVASP-52630 (E_g,O 0.351 eV, c = 5.335, 33% of Σx²), K3P JVASP-8149 (c = 3.582, 10%), Ca3N2 JVASP-36445 (c = 3.806).
  - Without the top five, p̂_c = 1.688.
  - The first-order c·u regressor is unstable when ⟨1/E⟩ is driven by a near-zero gap. b1 is therefore weak evidence either way.
- **b2: exact rigid shift of each OPT spectrum with a real exponent p.**
  - **p\* = 1.88 (CI 1.79–1.96)**, interior to the grid. Rule: **consistent with L2; excludes L1 and L3.**
  - κ̂ (slope of y on the exact L2 prediction) = 0.939 (CI 0.902–0.978).
  - Slopes of the exact predictions on the paper's u: L1 1.350, L2 2.591, L3 3.761.
- **b3: real-spectra bands ("A37-H1r", a new analysis that does not replace the frozen H1).**
  - Pooled c_real: c10 1.158, median 1.387, c90 1.620.
  - Bands: L1 [1.058, 1.720], **L2 [2.215, 3.339]**, L3 [3.373, 4.959]; no overlap. The frozen synthetic L2 band was [2.030, 2.556].
  - Applying the frozen H1 rule:
    - the paper's p̂_eff,L CI 2.411–2.644 → **supported (CI inside the real-spectra L2 band)**;
    - the sample CI 2.282–2.563 → supported.
  - **The frozen H1 decision remains "inconclusive"**. A37-H1r is reported alongside it, not instead of it.

## F. A37-c exact decomposition of y [SUM.A37c_decomposition; fig `fig_a37c_decomposition.png`]
The identity residual is at most 3.9 × 10⁻¹⁶.

| | P_L (n = 252) | Placebo (n = 38) |
|---|---|---|
| Mean y_spec | 0.335 | 0.079 |
| Mean y_E (transition-energy term) | 0.329 | 0.067 |
| Mean y_F (oscillator-strength term) | 0.006 | 0.011 |
| Median y_spec | — | 0.090 |
| Median y_E | — | 0.057 |
| Median y_F | — | 0.013 |
| **share_E** | **0.982 (CI 0.965–0.998)** | **0.855 (CI 0.652–1.149)** |
| share_F | 0.018 (CI 0.002–0.035) | 0.145 (CI −0.149 to 0.348) |
| Label (frozen rule) | "predominantly a transition-energy effect" | none |

In the placebo set, the oscillator-strength share is not distinguishable from 0 or from 0.3.

## G. A37-d placebo mechanism [SUM.A37d_placebo; SF; fig `fig_a37d_placebo_shift.png`]
- **Shift function: median ΔE_q = E_q,MBJ − E_q,OPT (eV), with CIs [SF].**

  | q | Placebo (median Δ = 0.031 eV) | P_L (median Δ = 1.675 eV) | P_L, ΔE_q/Δ |
  |---|---|---|---|
  | 0.05 | 0.051 (0.026–0.096) | 1.731 | 1.046 |
  | 0.10 | 0.052 (0.000–0.090) | 1.745 | 1.023 |
  | 0.25 | 0.022 (−0.009 to 0.092) | 1.861 | 1.058 |
  | 0.50 | 0.028 (−0.041 to 0.158) | 2.301 | 1.289 (1.203–1.384) |
  | 0.75 | **0.249 (0.106–0.359)** | 2.887 | 1.566 |
  | 0.90 | **0.460 (0.259–0.763)** | 3.230 | 1.921 (1.787–2.042) |

- **Edge against high energy (placebo):** D = ΔE_0.10 − ΔE_0.75, median −0.150 (CI −0.246 to −0.042). Frozen label: **high-energy-concentrated.**
  - ΔE_0.10 − Δ: median 0.021 (CI −0.031 to 0.048). So "the optical edge moves although the gap does not" is **not** supported: the edge moves with the gap, by about 0.05 eV.
  - In P_L the same pattern is larger: D = −0.823 (CI −0.972 to −0.711). TB-mBJ stretches the spectrum (κ > 1 at high energy) as well as shifting it.
- **Region shares of ε_O − ε_M, placebo:**
  - E < E_g + 2 eV: 0.700 (0.458–0.867);
  - E_g + 2 ≤ E < E_g + 8 eV: 0.301 (0.142–0.561);
  - E ≥ E_g + 8 eV: −0.001.
  - P_L: 0.521, 0.515 and −0.036.
  - Read with the shift function: most of the ε change is booked at low energy, where ε₂/ω is large. What moves, however, is the upper part of the spectrum, together with a small loss of oscillator strength (median ln R = −0.013).
- **Tracking (placebo):** no Spearman ρ meets the frozen "tracks" rule.
  - y_spec: with ln ε̄_O −0.106 (CI −0.468 to 0.268), with E_g,O −0.021, with atom count 0.215 (CI −0.146 to 0.551).
  - ΔE_0.50: with ln ε̄_O 0.219 (CI −0.184 to 0.566).
  - Kruskal–Wallis across families: p = 0.880. Group medians: other 0.094 (n = 19), oxide 0.119 (6), chalcogenide 0.086 (6).
  - With n = 38 the CIs are wide. The paper's "less at high ε" pattern is not reproduced here, nor excluded.

## H. Failures and caveats (plain)
- **f-sum premise inconclusive.** It misses the 90% share criterion (88.1%).
- **b1 unstable.** The specified first-order regressor is leverage-dominated by small-gap entries, with a wide CI. b2 is the stable estimate, but it was frozen as a secondary analysis, not the primary.
- **Spectra are truncated.** They contain about 71% of the PAW f-sum. All c, p\* and band results refer to the spectra as JARVIS ran them (IPA, no local fields, CSHIFT 0.1 eV).
- **Placebo sample is small.** n = 38; the mechanism is described, not established for all 82 placebo entries.
- **One exclusion comes from a missing index MD5, not a bad file.**
- **The real-spectra bands change the interpretation of H1** (supported under A37-H1r) **but not the frozen decision.** Any manuscript use must label it as a new analysis.

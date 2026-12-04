# Amendment A-37: analysis plan for JARVIS frequency-dependent spectra (OptB88vdW and TB-mBJ)

**Status:** frozen before any spectrum in the sample was downloaded or any result computed. The UTC freeze time and SHA-256 of this file are in `research/FREEZE_HASHES_A37.txt`. Nothing in the frozen v1.0 protocol (RESEARCH_FREEZE.md and companions) or in `research/AMENDMENTS.md` is changed. Every analysis below is a **new analysis**, labelled A37-a … A37-e. None of them replaces or re-decides the frozen H1–H5; the frozen H1 decision ("inconclusive", p̂_eff,L = 2.522, CI 2.411–2.644) stands as recorded.

**Author / review:** written by an AI agent; no human scientific review. Any change after this freeze is a new amendment marked **post hoc**.

**What was known when this plan was written** (no outcome data from the sample):
- The feasibility checks in `review/REVISION_FEASIBILITY.md` §1.2 on three entries (Si JVASP-1002, MgO JVASP-116, C JVASP-91; none of them is in the sample below). They motivate the analyses and the window choices; they are not part of the sample.
- File metadata from the figshare raw-files index (names, URLs, sizes, MD5) and the frozen analysis table (`results/raw/run_20261201T022312Z/01_build/analysis_table.csv.gz`). The sample was drawn from these alone; sizes were used to fit the data budget.

## 1. Data

- **Source.** figshare "JARVIS-DFT-Raw-files" (doi:10.6084/m9.figshare.13154159, CC BY 4.0), index `figshare_data-10-28-2020.json` (file 25295732; index zip SHA-256 1867e580…a6e4, full value in `results/revision/spectra/candidates_meta.json`). Keys `OPT-LOPTICS` (OptB88vdW LOPTICS run) and `TBMBJ` (TB-mBJ LOPTICS run); one `JVASP-n.zip` per entry and level.
- **Candidates** (`results/revision/spectra/candidates.csv`, SHA-256 c946fbb4…e5e5): P_L entries with both zips 642 of 861; placebo entries with both zips 62 of 82. Populations exactly as in `src/pennresp/jarvis.py` (`pop__P_L`, `pop__P_placebo` of the frozen analysis table).
- **Transfer budget.** Hard cap 0.92 GB cumulative (index + all zips + any retries); planned 0.895 GB (index 6.0 MB + sample 889.3 MB). Each zip is downloaded into its own empty scratch directory, MD5-checked against the index, parsed by streaming `vasprun.xml` out of the zip (never extracted to disk), and deleted before the next download. Never more than one zip (max 6.6 MB) on disk. The run is resumable (an entry with a complete `.npz` is skipped). Requests are spaced ≥ 1 s apart (figshare guidance). A failed download is retried up to 2 times; an MD5 mismatch after retries excludes the entry (logged).
- **Kept:** per entry and level, float32 arrays of the native energy grid E, trace-averaged ε₁ and ε₂ ((xx+yy+zz)/3), the first-point components ε₁,xx/yy/zz(0), and scalars NELECT, NBANDS, cell volume (final structure), CSHIFT, number of `<dielectricfunction>` blocks. Files: `results/revision/spectra/arrays/<jid>.npz`; manifest `results/revision/spectra/manifest.csv` (URL, expected MD5, computed MD5, bytes, SHA-256, UTC time, status); re-fetch = rerun `scripts/spectra/s03_fetch.py`. Target < 50 MB kept.
- **Block choice.** If `vasprun.xml` has several `<dielectricfunction>` blocks, use the one with `comment="density-density"`; if none is labelled, the first. Within a block, `<imag>` → ε₂ and `<real>` → ε₁; columns (E, xx, yy, zz, xy, yz, zx).

## 2. Sample (frozen; `scripts/spectra/s02_sample.py 255 40`, output `results/revision/spectra/sample.csv`, SHA-256 914756ed61d1133574edc89310f6a346419baf632bfec40eb1642c30ba6d0095)

- **P_L: 255 entries (250 reduced formulas).** Strata = anion family (frozen `family` column) × u quintile, with quintile cut points over all 861 P_L entries (0.0791, 0.1075, 0.1375, 0.1708). Proportional allocation over candidate counts per stratum, largest-remainder rounding. Within a stratum: random order from `numpy.random.default_rng([20261130, crc32("A37_sample_P_L")])`, formulas not yet selected first. Composition: oxide 86, other 47, pnictide 52, mixed-anion 40, fluoride 13, chalcogenide 12, Cl/Br/I halide 5; u quintiles 54/53/48/48/52.
- **Placebo: 40 entries (40 formulas)** of the 62 candidates. Strata = family × (ε̄_O below / at or above the candidate median 13.21); same allocation; rng `crc32("A37_sample_placebo")`. Composition: other 20, oxide 7, chalcogenide 6, mixed-anion 3, fluoride 2, pnictide 2.
- 260 + 40 would have needed 0.912 GB; 255 + 40 was chosen to stay under 0.9 GB (decided on file sizes only).
- **Representativeness check (reported, no decision):** sample vs all 861 P_L entries on medians of u, y, ε̄_O, E_g,O, Δ; and p̂_eff (through-origin OLS of the paper's y on u) in the analysed sample with its cluster-bootstrap CI.

## 3. Conventions (all analyses)

- Spectra are trace averages, ε₂(E) = (ε₂,xx + ε₂,yy + ε₂,zz)/3, likewise ε₁. Integrals are trapezoidal on the native grid of each spectrum; integrands containing 1/E are set to 0 at E = 0. No interpolation between levels except where stated (none below).
- **Common range** of an entry: [0, E_c], E_c = min(E_max,O, E_max,M); each spectrum is truncated to its grid points with E ≤ E_c.
- F = ∫₀^{E_c} E ε₂ dE (eV²); ε_spec − 1 = (2/π)∫₀^{E_c} ε₂/E dE; ⟨E⁻²⟩_F = ∫ε₂/E dE / F over the same range.
- ħω_p,A = 37.132766·√(N_v,A/V) (convention A, the paper's); ħω_p,PAW = 37.132766·√(NELECT/V_vasprun). f-sum reference (π/2)(ħω_p)².
- **c window (primary):** c = ⟨1/E⟩_w⟨E²⟩_w^{1/2}, w ∝ ε₂/E, over grid points with E_g ≤ E ≤ 30 eV, where E_g is the dft_3d gap of that level (`optb88vdw_bandgap` for OPT spectra, `mbj_bandgap` for MBJ). **Sensitivity:** full grid, 0 < E ≤ E_max. c_O (OPT spectrum) is the primary per-entry c, because u and E_P are defined at level O.
- The paper's y, u, Δ, E_P, ε̄ come unchanged from the frozen analysis table (dft_3d values).
- **Uncertainty:** cluster bootstrap by reduced formula, B = 4,000, percentile 95% CIs, generator `default_rng([20261130, crc32(<analysis name>)])` (same scheme as A-05). Medians and ratios-of-means are bootstrapped as statistics of the resampled set. No multiplicity adjustment (no new confirmatory family is created; decisions below are labelled per analysis).

## 4. Validation (A37-e), applied first; exclusions apply to every analysis

Per entry and level:
- **V0** parse/MD5 failure, missing block, fewer than 1,000 grid points, non-monotonic grid → exclude.
- **V1 first point vs dft_3d:** max over xx, yy, zz of |ε₁,ii(0) − eps_i|/eps_i (OPT vs `epsx/y/z`; MBJ vs `mepsx/y/z`, values in the frozen analysis table) > 1% at either level → exclude the entry.
- **V2 Kramers–Kronig:** |1 + (2/π)∫₀^{E_max} ε₂/E dE − ε₁(0)|/ε₁(0) (trace, full native grid) > 1% at either level → exclude the entry.
- Also reported, no exclusion: counts with V1 or V2 mismatch above 0.1%, and the agreement of y_spec (common range) with the paper's y.
- Every exclusion is logged in `results/revision/spectra/validation.csv` with the reason.

## 5. Analyses

### A37-a f-sum test (L2 premise and band truncation)
- Per entry: R = F_M/F_O over the common range. Report median and mean of ln R (P_L and placebo) with CIs, share of entries with |ln R| ≤ 0.02 and ≤ 0.05.
- Per entry and level: S_A = F/((π/2)ħω_p,A²) and S_PAW = F/((π/2)ħω_p,PAW²). Report medians and 10–90% ranges.
- Truncation diagnostics: Spearman ρ of S_PAW and of ln R with the number of atoms and with NBANDS/(NELECT/2); cumulative share of F reached by 30 eV.
- **Decision rule (L2 oscillator-strength premise between the two levels):** *supported* if the 95% CI of mean ln R (P_L) lies inside [−0.02, +0.02] **and** ≥ 90% of P_L entries have |ln R| ≤ 0.05; *rejected* if the CI of mean ln R lies entirely outside [−0.02, +0.02]; otherwise *inconclusive*.
- **Truncation claim:** "the spectra miss a material part of the f-sum" is allowed only if median S_PAW (P_L, OPT) < 0.90; S_A is reported but not used for this claim (convention A ignores semicore electrons that VASP includes, feasibility §1.2 item 3).

### A37-b per-entry c and re-estimated exponent (new analysis; re-tests H1 without replacing it)
- **b1 (primary):** p̂_c = through-origin OLS of y on x = c_O·u (P_L sample after validation), cluster-bootstrap CI. Sensitivity: c_O from the full grid. Also reported: median, 10th and 90th percentile of c_O (window and full grid) and of c_M, next to the synthetic PC2 values (c10 1.065, median 1.122, c90 1.228).
- **b2 (exact rigid shift):** for each entry and real p ∈ [0, 5] (step 0.01), the OPT spectrum rigidly shifted by Δ under g_p(ω) = ((ω−Δ)/ω)^{p−1} gives ε'−1 = (2/π)∫ε₂(E)E^{p−1}/(E+Δ)^p dE (generalises `physics.shifted_eps_minus_one` to real p), and y_pred(p) = ln[I₀/I_p] with I₀ = (2/π)∫ε₂/E dE and I_p = ε'−1, both over the full OPT grid 0 < E ≤ E_max,O (Δ = the paper's dft_3d gap change). p* = argmin_p Σ_i (y_i − y_pred,i(p))² over the grid. CI by cluster bootstrap (argmin recomputed per resample). Also reported: κ̂ = through-origin slope of y on y_pred(2).
- **Decision rules for b1 and b2:** for k ∈ {1, 2, 3}: *consistent with L_k* if the 95% CI lies inside [k − 0.3, k + 0.3] (0.3 = the frozen meaningful difference MEANINGFUL_DP); *excludes L_k* if the CI does not intersect [k − 0.3, k + 0.3]; otherwise *inconclusive for L_k*.
- **b3 (real-spectra bands, "A37-H1r"):** per entry, c_real,k = y_pred,i(k)/(k·u_i) for k = 1, 2, 3 (u from the paper, so c_real carries both spectral shape and the ħω_p,A convention). Pooled c10, c90 over all entries and k; bands [k·c10 − 0.1, k·c90 + 0.1] (the frozen SAP §4 construction with real instead of synthetic spectra). The frozen H1 rule (supported if CI inside the L2 band, rejected if entirely outside, else inconclusive) is then applied to (i) the paper's p̂_eff,L CI 2.411–2.644 and (ii) the sample's p̂_eff CI. Reported as A37-H1r; the frozen H1 decision is not changed.

### A37-c exact decomposition of y
- Per entry, on the common range: y_spec = ln[(ε_spec,O − 1)/(ε_spec,M − 1)] = y_F + y_E, with y_F = ln(F_O/F_M) (oscillator-strength / matrix-element term) and y_E = ln(⟨E⁻²⟩_F,O/⟨E⁻²⟩_F,M) (transition-energy term). The identity is exact; the numerical residual is reported.
- **Shares** per population (P_L, placebo): share_E = mean(y_E)/mean(y_spec), share_F = 1 − share_E, with CIs; plus medians of y_F and y_E.
- **Claims:** "y is predominantly a transition-energy effect" in a population if the CI of share_E has lower bound ≥ 0.8; "the oscillator-strength term contributes materially" if the CI of share_F excludes 0 and |share_F| ≥ 0.2; otherwise state the shares with CIs and no qualitative label.

### A37-d placebo mechanism
- **Shift function.** For each level, W(E) = ∫₀^E ε₂/ω dω / ∫₀^{E_c} ε₂/ω dω (weight of each energy in ε−1). E_q = smallest grid energy with W ≥ q (linear interpolation between grid points). ΔE_q = E_q,M − E_q,O for q ∈ {0.05, 0.10, 0.25, 0.50, 0.75, 0.90}. Report medians with CIs in placebo and P_L (P_L also as ΔE_q/Δ).
- **Edge versus high energy (placebo):** D = ΔE_0.10 − ΔE_0.75 per entry. *Edge-concentrated* if the CI of median D lies above 0; *high-energy-concentrated* if below 0; otherwise *not localised*. Separately: "the optical edge moves although the fundamental gap does not" if the CI of median (ΔE_0.10 − Δ) lies above 0.
- **Region decomposition (descriptive):** share of (ε_spec,O − ε_spec,M) from E < E_g,O + 2 eV, E_g,O + 2 ≤ E < E_g,O + 8 eV, and E ≥ E_g,O + 8 eV (ratio of means, with CIs), placebo and P_L.
- **Tracking:** Spearman ρ of y_spec and of median-shift ΔE_0.50 with ln ε̄_O, E_g,O and number of atoms (placebo; CIs). "Tracks X" only if the CI excludes 0 and |ρ| ≥ 0.2 (the frozen MEANINGFUL_RHO). Kruskal–Wallis of y_spec across families with n ≥ 5 (descriptive p).
- The decomposition A37-c in the placebo set tells whether the placebo offset is oscillator strength (y_F) or transition energy (y_E).

## 6. Allowed claims and failure handling

- Claims are limited to the decision rules above, about **this sample** of JARVIS IPA spectra (no local fields, CSHIFT 0.1 eV, NBANDS as run). No claim about real materials or experiment follows from A-37.
- A37-b and A37-H1r may be described as "re-tests of the L2 interpretation with real spectra", never as a change of the frozen H1 result.
- If fewer than 200 P_L entries or fewer than 25 placebo entries pass validation, results are still reported with that flag.
- Every failure (download, MD5, parse, validation, budget cap reached) is reported plainly in `results/revision/spectra/LOG.md`.
- Scripts: `scripts/spectra/` (s01 index, s02 sample, s03 fetch/parse, s04 analysis, s05 figures). Results: `results/revision/spectra/`. Python: `.venv/bin/python -I`; at most 2 CPU cores.

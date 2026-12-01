# Experiment protocol (computational) — frozen v1.0, 2026-11-30

Implement exactly in this order. Every script lives in `src/` or `scripts/`, never in a data folder; any Python that reads downloaded files runs as `python3 -I` (or `.venv/bin/python -I`). Seeds: 20261130 for everything random. Outputs go to `results/` (raw outputs immutable; new runs get new timestamped folders).

## 0. Environment
`python3 -m venv .venv && .venv/bin/pip install numpy scipy pandas matplotlib` (record `pip freeze` to `results/env_freeze.txt`). Stdlib-only fallbacks are acceptable for parsing.

## 1. Data (already downloaded; re-fetch with `sh scripts/fetch_data.sh`)
- `data/raw/jarvis_dft3d/jdft_3d-9-24-2025.json.zip` (SHA-256 f9e0a330…f7f5)
- `data/raw/refractiveindex_info/rii-db-e6d15e364f70de1cad8a96a20f75689f2fba8b21.tar.gz` (SHA-256 fcfe11b5…5c3d)
- `data/raw/matbench_expt_gap/matbench_expt_gap.json.gz` (SHA-256 783e7d14…75b2)
Verify checksums first; abort on mismatch.

## 2. Variable construction (per JARVIS entry)
Parse MBJ fields from strings; "na" → missing. Compute ε̄_O, ε̄_M (trace/3), E_g,O, E_g,M, Δ, V = |det(lattice_mat)|, N_v (convention A and B, MATHEMATICAL_FORMULATION Table 1), n_e, ħω_p = 37.1324·√n_e, E_P, u, y. Reduced formula from `atoms.elements` counts (gcd-reduced). Anion family: oxide (O only anion), fluoride, other halide (Cl/Br/I), chalcogenide (S/Se/Te, no O), pnictide (N/P/As/Sb, no O/S/Se/Te/halogen), mixed-anion (≥2 of the above classes), other. Anions = O, S, Se, Te, F, Cl, Br, I, N, P, As, Sb when the compound also contains an element of lower electronegativity from groups 1–3/12–14; otherwise "other".

## 3. Inclusion rules (P_all)
I1 paired: E_g,O, E_g,M, all six ε components present.
I2 `dimensionality` ∈ {"3D-bulk", "intercalated ion"}.
I3 non-magnetic: |`magmom_outcar`| < 0.05 μB per cell.
I4 no element of Ce–Yb, Th–Cm; no noble gases.
I5 E_g,O ≥ 0.1 eV.
I6 Δ ≥ 0.05 eV (entries with 0 ≤ Δ < 0.05 go to P_placebo; Δ < 0 are counted and reported, excluded).
I7 1 < every ε component < 100.
I8 all elements present in Table 1.
Do **not** use `ehull` (implausible values). Expected counts ≈ probe: 4,567 (P_all), 861 (P_L). Write the inclusion flow to `results/tables/inclusion_flow.csv` and figure S1.

## 4. Subsets
P_L, P_F, P_TM, P_placebo as in SAP §1; ICSD subset (`icsd` non-empty); DFPT subset (`dfpt_piezo_max_dielectric_electronic` numeric).

## 5. Order of operations (outcome-blind steps first)
1. Checksums; build tables; inclusion flow (no outcome statistics).
2. **PC1** (statistical recovery) and **PC2** (physical calibration) on synthetic data only (§8). Write `results/calibrated_bands.json` with timestamp. Commit/hash this file before step 3.
3. NC3 sign concordance and NC2 placebo (these use y but not its relation to u; still run after step 2).
4. H1 primary (P_L).
5. H2, H3, H4 (P_all, P_F).
6. Experimental arm (§6–7), H5 and baselines B1–B7.
7. NC1 permutation; sensitivity S1–S13; heterogeneity S12.
8. Figures/tables (§9). 9. Write `results/RESULTS_SUMMARY.md` with every pre-specified result, including failures.

## 6. Experimental matching (P_exp)
1. From `database/catalog-nk.yml` (shelf `main`), take pages whose current DIVIDER does not contain any of: film, amorphous, liquid, gas, nanoparticle, 2D, flake, model, simulation, monolayer (case-insensitive); also drop pages whose PAGE name or YAML COMMENTS contain "film", "amorphous", "nanoparticle", "thin", "liquid", "melt", "doped", "alloy", "%". Temperature: if COMMENTS give a temperature, keep only 283–303 K (20 ± 10 °C).
2. Book → reduced formula; drop books that do not parse or are elements' allotrope pages other than the crystal named (C: diamond only).
3. Polymorph assignment: if text (book/page/divider/comments) contains a keyword, require the JARVIS `spg_number`: rutile 136; anatase 141; brookite 61; wurtzite 186; zinc blende/zincblende/sphalerite 216; diamond 227; rocksalt/rock-salt 225; fluorite 225; corundum/sapphire 167; α-quartz/quartz 152 or 154; calcite 167; aragonite 62; spinel 227; perovskite: any; 6H-SiC 186; 4H-SiC 186; 3C-SiC 216. Without a keyword, choose the P_all entry with the formula having the lowest `formation_energy_peratom`. If two keywords conflict, drop.
4. ε_exp: WDD extrapolation (MATHEMATICAL_FORMULATION §7) using E_ref = MBJ gap of the matched entry for the window; for formula-type pages evaluate the refractiveindex.info formula types 1–9 per the database documentation (formula 1/2 Sellmeier, 3 polynomial, 4 RefractiveIndex.INFO, 5 Cauchy, 6 gases (exclude), 7 Herzberger, 8 Retro, 9 Exotic) within the stated wavelength range only; tabulated pages need ≥ 5 points in the window. Anisotropy: pages ending `-o`/`-e` (uniaxial) or `-alpha/-beta/-gamma`/`-x/-y/-z` (biaxial) combined as stated; unpaired anisotropic pages dropped.
5. Material ε_exp = median of eligible page values; record page count and spread (max−min).
6. E_ref,V1 = Matbench `gap expt` for the reduced formula (if > 0).
Write `results/tables/experimental_matches.csv` (formula, jid, spg, pages used, ε_exp, spread, E_ref V1/V2, keyword used).

## 7. Analyses
As in SAP §2–7. Bootstrap: resample reduced formulas with replacement (all entries of a formula together), 4,000 resamples, percentile CIs.

## 8. Positive controls (synthetic; label every output "SYNTHETIC")
**PC1 statistical recovery.** For p ∈ {1, 2, 3}, 500 replicates of n = 861: draw E_g,O ~ LogNormal(ln 3 eV, 0.5) truncated [0.1, 12]; ħω_p ~ Uniform(14, 30) eV; E_P = E_g,O·(1 + Gamma(2, 0.6)); ε_O = 1 + (ħω_p/E_P)²; Δ ~ Uniform(0.05, 3)·(0.3 + 0.7·Beta(2,2)); ε_M from Eq. (1) with true p; add noise ln-normal σ = 0.02 to ε−1 at each level and multiplicative valence-count error LogNormal(0, 0.10) to ħω_p used in the estimator; 300 synthetic formula clusters of random size. Estimate p̂ and bootstrap CI (500 resamples per replicate). Report bias and coverage.
**PC2 physical calibration.** 2,000 synthetic ε2 spectra: sum of K ~ U{1..6} Tauc–Lorentz oscillators with gap E_t ~ U(1, 9) eV, centres E_t + U(0.5, 8) eV, widths U(0.3, 4) eV, random positive amplitudes; grid 0–60 eV, 6,000 points. Compute ε1(0) by ε1(0) − 1 = (2/π)∫ε2/ω dω and ω_p² = (2/π)∫ω ε2 dω (spectral f-sum, so no valence counting). For Δ ∈ {0.3, 1.0, 2.0} eV apply exact L1/L2/L3 transformations (MATHEMATICAL_FORMULATION §2), compute y, u, and per-spectrum c = (y/u)/p. Report distribution of c; derive bands per SAP §4. Also verify on a single Lorentz oscillator that p̂ = 1, 2, 3 to 1e-6 (analytic check).
**Physics check of constants:** ħω_p(Si diamond, a = 5.431 Å, 8 e per atom… i.e. 4 e × 8 atoms/160.2 Å³) must equal 16.6 ± 0.1 eV.

## 9. Planned figures and tables (main ≤ 7 display items)
- Fig. 1 Design: (a) schematic of the paired contrast (human-reviewed schematic, not data); (b) distributions of E_g,O, Δ, ε̄_O in P_all and P_L; (c) inclusion flow numbers.
- Fig. 2 H1: y vs u in P_L (hexbin), fitted p̂ line with CI, L1/L2/L3 calibrated reference lines; inset: PC2 c distribution.
- Fig. 3 Forest plot of p̂ for P_L, P_all, families (S11), P_F conventions A/B (H4), P_TM, ICSD, DFPT-covariate (S7).
- Fig. 4 H2: cross-section ln(ε̄_M−1) vs ln E_g,M with 300 random within-material arrows (O→M); panel of β_W, β_B, δ with CIs and Penn decomposition bars.
- Fig. 5 H3: r vs b (hexbin) with Spearman ρ and CI; ρ(r, ln ħω_p) panel.
- Fig. 6 H5: ε_exp vs predictions B1–B5 (log axes) and MdARE bars with CIs; p̂_exp vs p̂_L.
- Table 1 Dataset characteristics (counts by family, gap ranges, median ε). Table 2 primary/secondary estimates with CIs, n, decisions.
- SI: controls (NC1 distributions, NC2, NC3, PC1 bias/coverage), sensitivity table S1–S13, heterogeneity S12, experimental matches list.
All figures: matplotlib, Arial/Helvetica 8–12 pt, colour-blind-safe palette, PDF + PNG, source CSV next to each figure.

## 10. Compute and storage
Expected < 30 min CPU, < 2 GB RAM. No further downloads. After the confirmatory run and final checks, delete `data/raw/*` (keep checksums + `scripts/fetch_data.sh`).

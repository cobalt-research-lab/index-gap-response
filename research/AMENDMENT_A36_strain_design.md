# Amendment A-36: strain-induced gap changes at one level of theory (design, frozen before production)

**Status:** new analysis requested by reviewers; not part of the frozen v1.0 protocol. Written before any production strain result was computed. Freeze time and SHA-256 are in `research/FREEZE_HASHES_A36.txt`. Any change after the first production result is a new amendment marked *post hoc*. For the user to merge into the AMENDMENTS.md table (this file does not edit it).

**What was computed before freezing (all non-production, listed for transparency).**
- Environment check: Si (JVASP-1002 volume, ase diamond cell) TB09 8³ reproduces the feasibility run (c = 1.13469, gap 1.30535 eV, ε = 10.74707) to 1e-9 with the relocated env (`results/revision/strain/env_check/`).
- Symmetry test on Si JVASP-1002 (TB09 0 %, 8³, 36 bands): ε = 10.7497 (x, y, z), confirming that symmorphic-only symmetry with tolerance 1e-5 reproduces the feasibility value (10.7471) to 0.03 %; non-symmorphic symmetry is rejected by the GPAW response code.
- Timing pilots (TB09 0 % ladder only, no strain state) on AlN (JVASP-39) and TiO2 rutile (JVASP-5). Their formulas are excluded from the sample. No permittivity–gap slope of any kind was computed before the freeze; the only slopes ever seen are the feasibility Si and MgO values (review/REVISION_FEASIBILITY.md), whose formulas (and C) are also excluded.

## 1. Question
Does a physical gap change (hydrostatic strain), computed at one level of theory, move ln(ε∞ − 1) along the cross-material (Moss-type) slope, and does the paper's level-swap slope (semilocal → gap-corrected potential at fixed structure) mimic it?

## 2. Level of theory (fixed)
- Code: GPAW 26.11.0, libxc 7.0.0, plane waves, PAW setups from gpaw-data 1.2.1 (TB09 uses the LDA setups, PBE the PBE setups), env `.gpaw_env/` (spglib 2.8.0 added for structure refinement).
- **TB09 (primary):** c fixed per crystal at its self-consistent value at the unstrained geometry, c₀. All strained TB09 SCF runs use c₀ (`xc={'name':'TB09','stencil':1,'c':c₀}`); the non-SCF band step always uses the c of its SCF.
- **TB09 with self-consistent c at each strain:** sensitivity, at −2 % and +2 % hydrostatic.
- **PBE** at the unstrained geometry only, for the level-swap slope and the PBE cross-material slope.
- Structures: the JARVIS OptB88vdW-relaxed structures (dft_3d 9-24-2025), refined to their exact space group with spglib (symprec 1e-3 Å), origin moved onto the atom that maximises the number of symmorphic operations, positions projected exactly onto that group. Volume changes < 1e-7. Clamped ions under strain (fractional coordinates fixed; no internal relaxation).
- Never mixed with JARVIS/VASP values.

## 3. Crystal selection (fixed; list in §10)
1. Pool: P_all of the frozen analysis table (`results/raw/run_20261201T022312Z/01_build/analysis_table.csv.gz`) with ≤ 6 atoms per primitive cell (feasibility budget, review/REVISION_FEASIBILITY.md §3: local feasibility for ≤ 6 atoms; the brief's ceiling is about 10), |magmom| < 0.05 μB, GPAW LDA and PBE setups for every element, formula not in {Si, MgO, C, AlN, TiO2}; one entry per reduced formula (lowest JARVIS formation energy per atom).
2. Groups: L = P_L (30 crystals, 60 %), N = P_all \ P_L (20).
3. Strata: 7 anion families × tercile of the JARVIS TB-mBJ gap (terciles within each group's pool). Generator `numpy.random.default_rng([20261201, 36])`: strata in random order, entries shuffled within stratum, round-robin one per stratum per round; first 30 (L) / 20 (N) are the sample, the rest an ordered reserve. Run order = a random permutation of the 50 from the same generator (so a run cut short is a random subsample). Script `scripts/strain/select_crystals.py --natmax 6`; output `results/revision/strain/inputs/sample_A36.csv` (hash in the freeze file).
4. Exclusions (logged in `runs/<JID>/EXCLUDED.json` and `driver_log.jsonl`), each replaced by the next reserve of the same group (at most 15 L, 10 N replacements):
   - TB09 SCF not converged in 300 iterations with both mixers;
   - metallization: TB09 fundamental gap ≤ 0.1 eV at any hydrostatic state (checked at −3 % first);
   - code error (traceback kept).
   A crystal whose PBE gap is ≤ 0.1 eV stays in the strain set but leaves the PBE comparisons.

## 4. Numerical settings (fixed; `scripts/strain/common.py`)
- Cut-off 500 eV for every crystal, state and functional.
- SCF: Γ-centred mesh at 4.0 Å⁻¹ (2π convention), integer mesh fixed at the 0 % geometry for all states of a crystal; Fermi–Dirac 1 meV; density convergence 1e-6; mixer Mixer(0.1, 5, 50) (the gentler mixer MgO needed), fallback Mixer(0.05, 5, 100); GPAW symmetry tolerance 1e-5, symmorphic operations only.
- Bands: 3× as many empty as occupied bands, nbands = 4·n_occ (n_occ from the PAW valence count), non-SCF with nbands + max(4, nbands/8) and convergence on nbands.
- **k-mesh (pilot protocol):** at 0 % TB09, Γ-centred meshes at densities 4.0, 5.5, 7.0, 8.5, 10, 12 Å⁻¹ (duplicates skipped); the first mesh M_k with |ε(M_k) − ε(M_{k+1})| < 0.02 is used for every TB09 state of that crystal. PBE: same ladder starting at the TB09 density. Not converged at 12 Å⁻¹ → largest mesh used, flagged, and a sensitivity analysis drops flagged crystals.
- **IPA ε∞ (matched to the paper's definition):** `gpaw.response` DielectricFunction, no local fields (G = 0 head), η = 0.1 eV (= JARVIS CSHIFT), intraband off, Hilbert transform on the nonlinear grid (domega0 0.02 eV), ε∞ = Re ε(ω = 0), trace/3 of x, y, z.
- **Gaps:** fundamental and direct gap on the converged non-SCF mesh (as JARVIS gaps are mesh gaps).

## 5. States per crystal (execution order)
TB09 0 % (SCF c₀ and k-ladder) → hydrostatic −3, +3, −2, +2, −1, +1 % (c₀) → biaxial −2, +2 % (F = diag(1+s, 1+s, 1) in the JARVIS Cartesian frame, ε_zz = 0, clamped) → PBE 0 % ladder → self-consistent-c −2, +2 %. One JSON per state in `results/revision/strain/runs/<JID>/`; resumable.

## 6. Estimands and estimators
Y = ln(ε∞ − 1); X = ln E_g (fundamental gap); ħω_p = 37.132766·√(N_v/V) eV with the paper's convention-A valence count and the strained volume; Z = Y − 2 ln ħω_p.
- **Primary β_strain:** within (fixed-effects) slope of Y on X over the 7 hydrostatic states (c₀), pooled over crystals: Σᵢ Σₛ (X−X̄ᵢ)(Y−Ȳᵢ) / Σᵢ Σₛ (X−X̄ᵢ)². Per-crystal OLS slopes β_i are also reported (with per-crystal dlnE_g/ds and R²).
- **Co-primary β_strain,Z:** the same with Z (removes the plasma-energy change in the Penn form).
- **β_B:** OLS (with intercept) of Y on X across the same crystals at 0 %, TB09 in GPAW; β_B,Z likewise with Z; β_B,PBE at PBE on crystals with a valid PBE gap.
- **Comparisons:** δ = β_strain − β_B and β_strain/β_B; δ_Z = β_strain,Z − β_B,Z; meaningful |δ| ≥ 0.15.
- **Level swap (within GPAW):** β_swap = Σ ΔXΔY / Σ ΔX² (through origin; Δ = TB09 − PBE at 0 %; density fixed, so ΔZ = ΔY). Compared with β_strain (D₁ = β_strain − β_swap) and with β_strain,Z (D₂ = β_strain,Z − β_swap, the like-for-like fixed-density comparison). Also β_swap/β_B on the PBE-valid set, to check whether GPAW reproduces the paper's ≈ 0.6.
- **Secondary:** direct gap in place of the fundamental gap (all of the above); biaxial ±2 % FE slope; self-consistent-c FE slope over (−2, 0, +2) versus the c₀ slope over the same three states; group L vs N (descriptive); leave-one-crystal-out range.
- **Uncertainty:** nonparametric bootstrap over crystals (4,000 resamples, `default_rng([20261201, crc32("A36"), crc32(tag)])`), all statistics recomputed jointly in each resample; percentile 95 % CIs; two-sided bootstrap p for zero. Holm across the two co-primary contrasts (δ, δ_Z).

## 7. Local-field benchmark (fixed)
- Crystals: the first 15 crystals in run order (replacements appended in the order they enter) that complete the primary set. The first 3 also get an ecut check (100 eV) at 0 %.
- States: TB09 (c₀, same mesh and bands) at −2, 0, +2 % hydrostatic; RPA (Hartree kernel) with local fields, ecut 50 eV, η = 0.1 eV, ω = 0, x/y/z trace; IPA from the same run.
- Estimand: FE slope of ln(ε_LF − 1) on X minus the same with ln(ε_IPA − 1) (and the Z versions); crystal bootstrap CI; meaningful |difference| ≥ 0.15. Also the mean ε_LF/ε_IPA at 0 %.

## 8. Decision rules (applied identically to δ, δ_Z, D₁, D₂, the direct-gap and sensitivity contrasts)
- CI inside (−0.15, +0.15): **equivalent** within the margin.
- CI excludes 0, |estimate| ≥ 0.15 and (co-primaries) Holm p < 0.05: **meaningfully different**.
- CI excludes 0, |estimate| < 0.15: **different, below the margin**.
- Otherwise: **inconclusive**.

## 9. Failure modes and allowed claims
- Fewer than 40 analysable crystals (exclusions or time): analyse what completed (random subsample by run order), state the shortfall, no equivalence claim if the CI is wider than ±0.15.
- Gap nearly strain-independent in most crystals (small Σ(X−X̄)²): FE dominated by a few crystals; report the leave-one-out range, and treat as inconclusive if the sign of δ changes on leaving out one crystal.
- Sign heterogeneity of dlnE_g/ds (e.g. Si-like indirect gaps): report the fraction and the slopes; the direct-gap secondary addresses it. No change of estimand.
- Self-consistent c differs from c₀ by a meaningful slope difference: report as level-of-theory dependence of the strain slope.
- k-ladder not converged: flagged sensitivity.
- **Allowed claims.** "Equivalent": within GPAW-TB09, a strain-induced gap change follows the cross-material slope for these ≤ 6-atom crystals. "Meaningfully different": the cross-material slope is not the intrinsic response at this level; if δ_Z is equivalent while δ is not, the difference is carried by the plasma-energy (density) channel. Level swap: it "mimics a physical gap change" only if D₁ (or D₂, stated which) is equivalent; "does not" only if meaningfully different. Not allowed: statements about experiment, about JARVIS/VASP absolute values, about cells larger than 6 atoms, about relaxed-ion strain, or about local fields beyond the 15-crystal benchmark.

## 10. Frozen crystal list
See the table appended below (generated from `results/revision/strain/inputs/sample_A36.csv` before hashing).

| run order | JVASP ID | group | formula | nat | spg | family | gap tercile | JARVIS TB-mBJ gap (eV) |
|---|---|---|---|---|---|---|---|---|
| 1 | JVASP-121176 | L | AlNO2 | 4 | 44 | mixed_anion | 1 | 2.700 |
| 2 | JVASP-133773 | L | NaBS2 | 4 | 166 | chalcogenide | 1 | 1.284 |
| 3 | JVASP-138862 | L | Na3OF | 5 | 221 | mixed_anion | 2 | 5.156 |
| 4 | JVASP-37015 | L | K2O | 6 | 71 | oxide | 2 | 5.259 |
| 5 | JVASP-117700 | L | BeS | 4 | 216 | chalcogenide | 2 | 4.187 |
| 6 | JVASP-36650 | L | MgSiN2 | 4 | 166 | pnictide | 3 | 5.470 |
| 7 | JVASP-138861 | L | NaOF | 3 | 6 | mixed_anion | 2 | 4.260 |
| 8 | JVASP-35159 | L | KNa2BN2 | 6 | 139 | pnictide | 2 | 3.928 |
| 9 | JVASP-3690 | L | KMgH3 | 5 | 221 | other | 3 | 5.500 |
| 10 | JVASP-36531 | N | HfZnN2 | 4 | 156 | pnictide | 3 | 3.241 |
| 11 | JVASP-56283 | N | Sr2IN | 4 | 166 | mixed_anion | 2 | 2.763 |
| 12 | JVASP-134145 | N | NaAgF4 | 6 | 2 | fluoride | 2 | 1.797 |
| 13 | JVASP-51015 | L | KHO | 6 | 4 | oxide | 3 | 6.816 |
| 14 | JVASP-116270 | L | LiH | 4 | 225 | other | 2 | 4.647 |
| 15 | JVASP-120937 | L | Na2CN2 | 5 | 12 | pnictide | 3 | 5.432 |
| 16 | JVASP-3843 | N | KTlO | 6 | 12 | oxide | 2 | 2.582 |
| 17 | JVASP-16410 | L | NaC | 4 | 71 | other | 2 | 5.325 |
| 18 | JVASP-139137 | L | NaAlF4 | 6 | 123 | fluoride | 3 | 10.868 |
| 19 | JVASP-133788 | N | NbBO4 | 6 | 82 | oxide | 3 | 4.578 |
| 20 | JVASP-116361 | L | NaPO3 | 5 | 160 | mixed_anion | 3 | 5.756 |
| 21 | JVASP-135777 | L | B3N | 4 | 1 | pnictide | 1 | 0.688 |
| 22 | JVASP-138743 | N | LiCuS | 3 | 216 | chalcogenide | 1 | 1.425 |
| 23 | JVASP-118409 | L | HF | 4 | 139 | fluoride | 2 | 4.405 |
| 24 | JVASP-78663 | N | BaCl2 | 3 | 225 | other_halide | 3 | 7.358 |
| 25 | JVASP-3702 | L | CaHCl | 6 | 129 | other_halide | 2 | 5.036 |
| 26 | JVASP-52492 | N | NbNO | 6 | 109 | other | 2 | 1.547 |
| 27 | JVASP-3228 | N | SrLiP | 6 | 194 | pnictide | 2 | 2.008 |
| 28 | JVASP-135321 | N | LiScO | 3 | 216 | oxide | 1 | 0.643 |
| 29 | JVASP-106119 | L | CaMgS2 | 4 | 166 | chalcogenide | 2 | 3.656 |
| 30 | JVASP-116129 | L | LiHO | 6 | 129 | oxide | 3 | 6.925 |
| 31 | JVASP-1924 | N | InBr | 4 | 63 | other_halide | 2 | 1.643 |
| 32 | JVASP-7762 | N | MgTe | 2 | 216 | chalcogenide | 3 | 3.494 |
| 33 | JVASP-66565 | N | BaNaCl | 3 | 216 | other_halide | 1 | 0.689 |
| 34 | JVASP-138119 | L | LiBeCl | 3 | 187 | other_halide | 1 | 1.023 |
| 35 | JVASP-98965 | N | BaLiSb | 6 | 194 | pnictide | 1 | 1.163 |
| 36 | JVASP-35953 | L | BeC2 | 6 | 136 | other | 1 | 2.144 |
| 37 | JVASP-350 | N | ZrO2 | 6 | 137 | other | 3 | 4.600 |
| 38 | JVASP-20882 | L | KMgF3 | 5 | 221 | fluoride | 3 | 10.642 |
| 39 | JVASP-36015 | N | HfC | 2 | 216 | other | 1 | 1.121 |
| 40 | JVASP-139544 | L | AlS | 4 | 42 | chalcogenide | 1 | 1.881 |
| 41 | JVASP-51407 | L | KHS | 6 | 11 | chalcogenide | 3 | 5.426 |
| 42 | JVASP-120169 | N | ScOF | 6 | 129 | mixed_anion | 3 | 5.457 |
| 43 | JVASP-2835 | N | BaAg2S2 | 5 | 164 | chalcogenide | 2 | 2.365 |
| 44 | JVASP-183536 | N | CdAuF3 | 5 | 8 | fluoride | 1 | 1.327 |
| 45 | JVASP-103521 | L | Al2CO | 4 | 187 | oxide | 1 | 2.904 |
| 46 | JVASP-135723 | L | CaBN | 3 | 6 | pnictide | 2 | 4.010 |
| 47 | JVASP-36977 | N | TlCdF3 | 5 | 8 | fluoride | 3 | 5.481 |
| 48 | JVASP-4047 | L | Li4NCl | 6 | 166 | mixed_anion | 1 | 2.919 |
| 49 | JVASP-120282 | L | LiF3 | 4 | 1 | fluoride | 1 | 1.668 |
| 50 | JVASP-54957 | L | MgCl2 | 6 | 51 | other_halide | 3 | 6.570 |

Ordered reserves (first 15 per group; full list in the CSV):

| group | rank | JVASP ID | formula | family | tercile |
|---|---|---|---|---|---|
| L | 31 | JVASP-8115 | KNaO | oxide | 2 |
| L | 32 | JVASP-121071 | P3H | other | 1 |
| L | 33 | JVASP-118598 | LiAlO | oxide | 1 |
| L | 34 | JVASP-38507 | NaBH4 | other | 3 |
| L | 35 | JVASP-4183 | BeCl2 | other_halide | 3 |
| L | 36 | JVASP-182765 | NaCaP | pnictide | 1 |
| L | 37 | JVASP-139135 | NaAlF2 | fluoride | 1 |
| L | 38 | JVASP-121175 | AlNO4 | mixed_anion | 3 |
| L | 39 | JVASP-101739 | CaHF | fluoride | 3 |
| L | 40 | JVASP-1645 | MgCN2 | pnictide | 2 |
| L | 41 | JVASP-8812 | KNO2 | mixed_anion | 2 |
| L | 42 | JVASP-36670 | Be3N2 | pnictide | 3 |
| L | 43 | JVASP-25416 | N | other | 2 |
| L | 44 | JVASP-134376 | CaSO | mixed_anion | 1 |
| L | 45 | JVASP-8138 | NaAlO2 | oxide | 3 |
| N | 21 | JVASP-65769 | Ba2SbBr | mixed_anion | 1 |
| N | 22 | JVASP-183389 | Sr2PtO3 | oxide | 1 |
| N | 23 | JVASP-3738 | SrHBr | other_halide | 3 |
| N | 24 | JVASP-134774 | MgSnF4 | fluoride | 3 |
| N | 25 | JVASP-104732 | KTiO2F | mixed_anion | 2 |
| N | 26 | JVASP-118851 | NaCaAs | pnictide | 2 |
| N | 27 | JVASP-117655 | AgAsO2 | other | 2 |
| N | 28 | JVASP-34247 | RbClO4 | mixed_anion | 3 |
| N | 29 | JVASP-133780 | NaBSe | chalcogenide | 3 |
| N | 30 | JVASP-2838 | K2PtSe2 | chalcogenide | 1 |
| N | 31 | JVASP-188040 | Ca3SbN | pnictide | 1 |
| N | 32 | JVASP-3114 | SrMg2N2 | pnictide | 3 |
| N | 33 | JVASP-38233 | Rb3Ir | other | 1 |
| N | 34 | JVASP-3033 | RbAuSe | chalcogenide | 2 |
| N | 35 | JVASP-36951 | BaHfO3 | oxide | 3 |

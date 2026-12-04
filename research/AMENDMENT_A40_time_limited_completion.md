# Amendment A-40: time-limited completion of the A-36 primary strain states on 8 crystals (partial A-36)

**Status:** amendment to A-36 (`research/AMENDMENT_A36_strain_design.md`), written and frozen on 2026-12-04 **before any A-36 estimand was computed** (no slope, δ, ratio or bootstrap statistic of the strain study exists at freeze time). Freeze time (UTC) and SHA-256 are in `research/FREEZE_HASHES_A40.txt`. For the user to merge into the AMENDMENTS.md table (this file does not edit it). Post-hoc fixes P-1 to P-3 (`results/revision/strain/LOG.md`) stay in force.

## 1. Why
Compute is limited today. The Mac overheated (98 °C) on 2026-12-01 and the user stopped all local DFT; HPC access is not yet available. The paper must be finalized this afternoon (2026-12-04). The frozen 50-crystal A-36 series (about 300–500 core-h, LOG.md) cannot be completed in time.

## 2. What is completed
- **Exactly these 8 crystals**, the crystals in the first 13 of the A-36 run order that have a finished TB09 0 % ladder (c₀) on the Mac, listed with A-36 run order:
  JVASP-133773 (2, NaBS2), JVASP-117700 (5, BeS), JVASP-36650 (6, MgSiN2), JVASP-35159 (8, KNa2BN2), JVASP-3690 (9, KMgH3), JVASP-36531 (10, HfZnN2), JVASP-56283 (11, Sr2IN), JVASP-51015 (13, KHO).
  Not in the set: the three crystals excluded under the frozen rule (JVASP-138862, -138861, -121176); JVASP-37015 (K2O; P-2 code error, no finished state) and JVASP-134145 (no finished state).
- **States:** the primary hydrostatic TB09 ladder (−3, −2, −1, 0, +1, +2, +3 %, c fixed at c₀, chosen mesh and bands from `tb09_ladder.json`) plus the unstrained PBE run (`pbe_ladder` → `pbe_h+0.0`). States already finished on the Mac are kept and not recomputed. Missing at freeze: 29 states (8 PBE ladders and 21 hydrostatic TB09 states; per-crystal list in the task log).
- **Code and settings:** A-36 §2 and §4 unchanged (GPAW 26.11.0, libxc 7.0.0, gpaw-data 1.2.1 setups, 500 eV, same meshes, mixers, bands, IPA ε∞). Dispatch only: `scripts/strain/run_states_a40.py` runs single named states with the unchanged `run_crystal.py` / `common.py` functions, so the states of one crystal can run in parallel. Every file it writes carries `host = "codespace"`.

## 3. Where it runs
- Two GitHub Codespaces (4-core, 16 GB), 4 single-threaded workers each, billed to the user's included free quota. The revision code is copied in with `gh codespace cp`; nothing is pushed to the public repository.
- Environment: GPAW 26.11.0 built against libxc 7.0.0, gpaw-data 1.2.1 setups (versions recorded in the log).
- **Validation gate (before any production state is accepted):** on a codespace, recompute JVASP-3690 `tb09_h+0.0` (the TB09 0 % ladder, c self-consistent) in a separate directory. Both ε∞ and the fundamental gap E_g must agree with the Mac file within 0.3 % (relative). If the gate fails, no codespace state is mixed with Mac states; the mismatch is reported and the A-40 analysis is not run on mixed data.
- **Dispatch order:** crystals with the fewest missing states first (3690, 36531, 117700, 36650, 51015, 35159, 56283, 133773); within a crystal, PBE ladder first, then the missing hydrostatic states in A-36 order (−3, +3, −2, +2, −1, +1).
- **Cutoff:** 14:00 CST (20:00 UTC) on 2026-12-04. Then the finished states are copied back (never overwriting an existing file), unfinished states are abandoned, and both codespaces are stopped and deleted.

## 4. What is deferred
- Biaxial ±2 %, self-consistent-c ±2 % and the local-field (RPA) benchmark, for all crystals (the biaxial states that already exist for JVASP-3690 and JVASP-36531 are not analysed).
- The other 42 crystals of the frozen 50 and all reserve replacements.
- These remain under A-36 for a later (HPC) run; A-40 does not cancel them.

## 5. Analysis (at the 14:00 CST cutoff)
- **Analysable crystal:** one of the 8 that (i) is not excluded under the frozen A-36 rule (TB09 SCF not converged with both mixers at any hydrostatic state; TB09 fundamental gap ≤ 0.1 eV at any hydrostatic state) and (ii) has all 7 hydrostatic TB09 states and the PBE run finished. A crystal whose PBE gap is ≤ 0.1 eV stays in the strain set and leaves the PBE comparisons (A-36 §3.4). No replacement is drawn under A-40. Crystals that are incomplete at the cutoff are listed as such and not analysed.
- **Estimands unchanged** (A-36 §6): primary β_strain and co-primary β_strain,Z (within/fixed-effects slopes over the 7 hydrostatic states); β_B and β_B,Z (TB09, 0 %, across the analysable crystals); β_B,PBE; δ, δ_Z, β_strain/β_B, β_strain,Z/β_B,Z; level swap β_swap (PBE → TB09 at 0 %, through the origin), D₁ = β_strain − β_swap, D₂ = β_strain,Z − β_swap, β_swap/β_B on the PBE-valid set; direct-gap versions as secondaries; per-crystal slopes and leave-one-crystal-out values.
- **Estimators and uncertainty unchanged:** the frozen functions of `scripts/strain/analyze.py` (crystal bootstrap, 4,000 resamples, percentile 95 % CIs, two-sided bootstrap p, Holm over δ and δ_Z), called by `scripts/strain/analyze_a40.py` with the inclusion rule above and bootstrap tag `A40_primary` (generator `default_rng([20261201, crc32("A36"), crc32("A40_primary")])`). Output `results/revision/strain/analysis_a40/`; figures by `scripts/strain/figures_a40.py` in `results/revision/strain/figures_a40/`.
- **Reporting:** the result is a **partial A-36 (n ≤ 8)**, not the frozen 50-crystal test. The A-36 §8 decision rules are applied as written and reported, but A-36 §9 applies (far fewer than 40 crystals): no equivalence claim unless the CI is inside ±0.15, and with n ≤ 8 a percentile bootstrap over crystals is coarse and its CIs are likely too narrow. The cross-material slopes β_B and β_B,PBE rest on ≤ 8 points and are weak. Every number is reported with its file path in `results/revision/strain/LOG.md` ("A-40 partial results").

## 6. Selection effects (stated, not corrected)
- **Run order:** the 8 crystals are not a random draw from the 50 in the sense intended by A-36 §3.3. They are the early part of a random run order, but filtered by which crystals had finished a TB09 0 % ladder on the Mac when it was stopped (a crystal with a slow or failing c-self-consistent SCF is less likely to be in the set; K2O and JVASP-134145 dropped out this way, and three of the first nine were excluded for SCF non-convergence).
- **Slow crystals may be missing:** crystals with the most missing states (JVASP-56283, JVASP-133773, JVASP-51015, JVASP-35159) run last and are the ones most likely to be incomplete at the cutoff; slow SCF convergence under strain may correlate with the gap–permittivity response. The analysable set is listed with every result.
- **Group and family balance:** the 8 are 6 L and 2 N (HfZnN2, Sr2IN), and pnictides are over-represented (3 of 8); group L vs N is not analysed.
- **Two hosts:** Mac and codespace states are mixed within crystals, only if the §3 gate passes; the host of every state is recorded in `analysis_a40/states.csv`.

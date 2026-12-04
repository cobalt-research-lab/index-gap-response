# A-36 §7 local-field (RPA) benchmark: log

Paths are relative to `commsmat-research/`. Status as of 2026-12-01T18:50Z.

## Status: blocked, no result
- **No local-field number exists.** 0 of 45 LF states (15 crystals × −2, 0, +2 %) finished; no ε, gap or estimand was computed. `results/revision/rpa/analysis/lf_crystals.csv` holds only the selection bookkeeping (run order, exclusions, ladder source, c₀, mesh, nbands), from a smoke test of the analysis script.
- **Why:** the RPA driver started at 16:28:39Z with 3 workers [`driver_rpa_log.jsonl`]. At about 16:46Z (last write to the GPAW logs in `runs/*/logs/`), all local DFT, including the strain driver and these 3 workers, was stopped because the Mac overheated (the strain LOG records 98 °C; `results/revision/strain/LOG.md`, "Local run stopped"). I did not stop or restart anything. Local runs are not resumed, because the stop was deliberate.
- **Where the workers had got to (from the GPAW text logs only):**
  - JVASP-133773 (NaBS2) and JVASP-117700 (BeS) were in the −2 % SCF at iterations 34–35, close to converged [`runs/<JID>/logs/lf_h-2.0_scf0.txt`].
  - JVASP-37015 (K2O) needed its own TB09 0 % ladder because the strain run has none. The primary mixer diverged again (energy about −1.3×10⁷ eV at iteration 25, the same failure as strain P-2) and the run went to the fallback mixer, which had reached iteration 61 when it was stopped [`runs/JVASP-37015/logs/tb09_ladder_scf0.txt`, `tb09_ladder_scf1.txt`].
  - None of these partial states was saved; all will be recomputed.
- **Mac time used:** 3 single-thread processes for about 18 min of wall time (16:28–16:46Z), about 0.9 core-hours, all lost.

## What is in place (resumable)
- `scripts/rpa/run_lf.py JID [--ecut-check]`: one crystal.
  - Imports the SCF, non-SCF and response code read-only from `scripts/strain/run_crystal.py`, with the P-1 legacy-calculator and P-2 fallback-mixer fixes, and the settings from `scripts/strain/common.py`.
  - Takes c₀, the chosen k-mesh and nbands from `results/revision/strain/runs/<JID>/tb09_ladder.json` (read-only) when that ladder finished with status ok. Otherwise it computes the TB09 0 % ladder itself with the same code.
  - Then runs TB09 (c₀ fixed) at −2, 0 and +2 % hydrostatic. Each state does SCF, non-SCF, the IPA spectrum (Hilbert transform, as in the primary states), and the RPA at ω = 0 with ecut 50 eV, η = 0.1 eV, x/y/z. From that RPA run it stores both ε_LF and the G = 0 head ε_NLF ("IPA from the same run").
  - With `--ecut-check`, the 0 % state also gets the 100 eV RPA.
  - Writes one JSON per state to `results/revision/rpa/runs/<JID>/`; finished states are skipped. Provisional exclusions (SCF failed with both mixers, or a gap ≤ 0.1 eV at ±2 %) go to `EXCLUDED_provisional.json`, and tracebacks to `ERROR_*.json`.
- `scripts/rpa/driver_rpa.py [--ncores 3]`: the scheduler.
  - Runs at most 3 workers at nice 10 and never writes under `results/revision/strain/`.
  - If the strain driver is running a crystal whose ladder is not yet written, it waits for that ladder instead of duplicating it.
  - Updates `review/progress.d/rpa.json` atomically (tmp + rename).
  - Resume: `python3 scripts/rpa/driver_rpa.py --ncores 3`, with system python3 (it needs pandas). The workers use `.gpaw_env/venv/bin/python`.
- `scripts/rpa/analyze_rpa.py` writes these files to `results/revision/rpa/analysis/`: `lf_crystals.csv`, `lf_states.csv`, `lf_per_crystal.csv`, `lf_ecut_check.csv`, `local_fields.csv` and `lf_leave_one_out.csv`.
  - It imports `fe_slope`, `lf_stats`, `boot` (4,000 crystal resamples, seed tag `lf`) and `verdict` read-only from `scripts/strain/analyze.py`, so the frozen estimands are exactly those the frozen analysis defines:
    - FE slope of ln(ε_LF−1) on ln E_g minus the same with ln(ε_IPA−1);
    - the Z versions;
    - the mean ε_LF/ε_IPA at 0 %.
  - Statistics labelled `extra (descriptive)` are additions: the ratios at ±2 %, the mean Δln(ε−1) at 0 %, and the FE slope with the Hilbert IPA.
- `scripts/rpa/figures_rpa.py` draws figures from those CSVs only, into `results/revision/rpa/figures/`.
- Untested end to end: no state finished, so the parts that run after the first state (the ε columns, the bootstrap and the figures) have not run on real output.

## Deviations from A-36 §7 (post hoc, decided 2026-12-01T16:25Z before any LF value existed)
- **Eager, provisional selection.** §7 takes the first 15 crystals in run order that complete the primary set. The primary set will take days, so the driver takes crystals in run order now and skips any crystal excluded so far (strain `EXCLUDED.json`, or a provisional exclusion found here by the same frozen rules). If a member is excluded later, the next crystal enters. The analysis records `strain_complete` for each member; the set is final only when every member has `COMPLETE.json`.
  - With the exclusions known now (run orders 1, 3 and 7), the provisional set is run orders 2, 4–6 and 8–18: JVASP-133773, 37015, 117700, 36650, 35159, 3690, 36531, 56283, 134145, 51015, 116270, 120937, 3843, 16410 and 139137.
  - The ecut check goes to the first 3 members: 133773, 37015 and 117700.
- **Replacements in run order:** only those drawn for genuine exclusions (strain P-3). This affects the set only if more than 35 crystals are excluded.
- **Own ladders:** crystals with no strain ladder get one computed here (same code and inputs). c₀ and the mesh are recorded in `runs/<JID>/source.json` with their source.
- **No ground-state reuse beyond c₀, mesh and nbands:** the strain runs save no `.gpw` files, so each LF state reruns its SCF.

## Note for whoever resumes
The strain driver (`scripts/strain/driver.py`) runs the same LF benchmark itself after its primary pass (`run_crystal.py --lf`). It writes `lf_h*.json` into `results/revision/strain/runs/` and also writes `review/progress.d/rpa.json`. If the HPC resume (`hpc/strain_resume_node.slurm`) runs that driver without `--no-lf`, it covers §7 and these scripts are redundant. Run one or the other, not both.

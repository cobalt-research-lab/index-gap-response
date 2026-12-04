# HPC jobs for the A-36 strain study (prepared 2026-12-01; nothing submitted)

Generic SLURM; set `ACCOUNT`, `PARTITION`, module names in `env_recipe.sh`, and copy the project (or `scripts/strain/`,
`results/revision/strain/inputs/`, `src/pennresp/`) to `$PROJECT`. All jobs use the frozen A-36 settings in
`scripts/strain/common.py`; any change is a new amendment.

| Job | Files | Work | Estimated cost (estimate, not measured on HPC) |
|---|---|---|---|
| Environment | `env_recipe.sh` | libxc 7.0.0 + GPAW 26.11.0 (MPI, ScaLAPACK) in a venv, about 300 MB | 0.5 h interactive |
| 100-crystal extension | `strain_extension_array.slurm` (+ `hpc/lists/extension_100.txt`) | 12 states per crystal, serial, ≤ 6 atoms (or ≤ 10 under a new amendment) | 1–3 core-h per ≤ 6-atom crystal from the local pilot timings → 100–300 core-h; ≤ 10 atoms: 300–1,500 core-h |
| HSE06 subset | `hse06_subset.slurm`, `hse06_gap.py` | 10–20 crystals × 3 strains, non-SCF HSE06 gaps on PBE orbitals | 5–50 core-h per state → 150–3,000 core-h |
| BSE subset | `bse_subset.slurm`, `bse_eps.py` | 5–10 crystals × 3 strains, BSE and RPA in the same band window; converge KD_BSE, NV/NC, ECUT_BSE on one crystal first | 50–500 core-h per crystal-strain → 750–15,000 core-h; memory > 16 GB per job |

Notes
- GPAW optics from hybrid orbitals are not available; HSE06 enters as gaps (scissor on TB09/PBE IPA spectra) or via VASP if licensed.
- BSE windows of 4+4 bands are toys; use them only for the BSE−RPA correction added to the converged RPA value, or converge the window.
- Keep `.gpw` files only per job (the scripts delete them); results are one JSON per crystal and state.
- Lists: write one JVASP ID per line to `hpc/lists/*.txt`; for HSE/BSE pick from the completed A-36 crystals by a rule fixed in the amendment that adds these runs (for example the first N in run order).

## HPC handoff (resume the running local series; written 2026-12-01T16:25Z)
The local driver is checkpointed: one JSON per crystal and state in `results/revision/strain/runs/<JID>/`, events in
`results/revision/strain/driver_log.jsonl` (replacements and retries are re-read on restart). To move it:

```bash
# on the Mac: stop the local run (finished states are kept; the state in progress is lost and recomputed)
pkill -f strain/driver.py; pkill -f run_crystal.py
rsync -a --exclude .gpaw_env --exclude data/raw ~/research-slop/commsmat-research/ HPC:commsmat-research/
# on the cluster
cd ~/commsmat-research && bash hpc/env_recipe.sh            # once
mkdir -p logs && sbatch --export=ALL,ACCOUNT=<acct>,PARTITION=<part>,NCORES=64 hpc/strain_resume_node.slurm
# back on the Mac after the job
rsync -a HPC:commsmat-research/results/revision/strain/ ~/research-slop/commsmat-research/results/revision/strain/
```
- Same design (`scripts/strain/common.py`, frozen hashes in `research/FREEZE_HASHES_A36.txt`), same `sample_A36.csv`
  and reserve order; post-hoc code fixes P-1 to P-3 are listed in `results/revision/strain/LOG.md`.
- Never run the local and the HPC driver on the same `runs/` at once.
- GPAW/libxc builds differ between the Mac and the cluster; results agree only to numerical precision, so record which
  states ran where (`finished_utc` in each JSON plus the job log). Do not mix codes (this is still GPAW).
- The 100-crystal extension (`strain_extension_array.slurm`) needs a new amendment fixing the extra crystals first.

## Local-field benchmark: run it once
`scripts/strain/driver.py` already runs the A-36 local-field benchmark (`run_crystal.py --lf`) after the primary strain pass, unless it is started with `--no-lf`. The separate `scripts/rpa/` driver (started on the Mac, stopped at 0 of 45 states when the Mac overheated) does the same job. On HPC, run only one of them:
- default: leave the strain resume job as it is, so it runs the benchmark itself, and do not start `scripts/rpa/driver_rpa.py`;
- or start the strain job with `--no-lf` and then run `python3 scripts/rpa/driver_rpa.py --ncores N`. Its analysis code (`analyze_rpa.py`, `figures_rpa.py`) has not yet run on real output.

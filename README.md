# index-gap-response

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24840546.svg)](https://doi.org/10.5281/zenodo.24840546)

Code, frozen protocol, run outputs and derived data for the paper *Within-crystal and cross-material
contributions to the computed refractive index–band gap trade-off* (in preparation for npj Computational
Materials).

## What the study does

Materials with wider band gaps tend to have lower refractive indices (the Moss-type trade-off). Across materials,
however, the gap changes together with composition, density and structure, so the cross-material slope does not
show how the index of one crystal responds when only its gap changes. JARVIS-DFT reports band gaps and
independent-particle electronic permittivities at two levels of theory, OptB88vdW and TB-mBJ, computed on the
same relaxed structure. For 4,468 non-magnetic, f-block-free 3D crystals, the step from OptB88vdW to TB-mBJ opens
the gap at fixed structure and composition. We use these pairs as a within-crystal experiment on the computed
data. We estimate an effective Penn exponent of the permittivity response, p_eff, and compare it with bands
calibrated before the analysis on synthetic spectra. We split the cross-material ln(ε − 1)–ln E_g slope into a
within-crystal part (β_W) and a between-material part (β_B), test a "super-Mossian" prediction and a filled-d
valence-count bracket, and test whether the response transfers to measured refractive indices of 49 crystals
from the refractiveindex.info database.

The protocol (hypotheses H1–H5, estimands, controls, decision rules) was frozen before the confirmatory analysis
(`research/`). Every later change is logged with its timing in `research/AMENDMENTS.md` (A-01 to A-35). The
published run is v1.2: protocol v1.0 with the experimental-arm integrity fixes A-18 to A-20 and the bug fixes
A-25 and A-26. Main results: the within-crystal slope is shallower than the cross-material slope at the TB-mBJ
level, with β_W = −0.569 and β_B = −0.926, δ = 0.357 (95 % CI 0.326–0.386; H2 supported). With the cross-section
taken at the OptB88vdW level, the through-origin δ falls to 0.094, but with an intercept in the first-difference fit
δ is 0.365 at that level and 0.627 at the TB-mBJ level (all post hoc). In light-element crystals, p_eff = 2.522
(2.411–2.644), which overlaps the upper edge of the oscillator-strength-conserving band (H1 inconclusive). H3
and H4 are rejected and H5 is not supported. All numbers are computed quantities (independent-particle
approximation without local-field effects), except in the experimental arm. Every number with its source file is
in `results/key_numbers.json`.

## Citation

A. Karavadi\*, R. L. Samuel\*, S. Padalkar, R. Babel, V. Adudodla and A. Boddu. Within-crystal and
cross-material contributions to the computed refractive index–band gap trade-off. *In preparation* (npj
Computational Materials), 2026. \*These authors contributed equally.

All authors: Texas Academy of Mathematics and Science, University of North Texas, Denton, TX, USA.
Corresponding author: Aneesh Karavadi (aneeshkaravadi@my.unt.edu).

Archived on Zenodo: version 2.0.0, DOI [10.5281/zenodo.24840546](https://doi.org/10.5281/zenodo.24840546); version 1.0.0, DOI [10.5281/zenodo.24704669](https://doi.org/10.5281/zenodo.24704669) (all versions: [10.5281/zenodo.24704668](https://doi.org/10.5281/zenodo.24704668)).

Machine-readable metadata: `CITATION.cff` and `.zenodo.json`.


## Version 2.0.0: post-review analyses

Each analysis was frozen as an amendment (with SHA-256 in `research/FREEZE_HASHES_A3*.txt` / `A40.txt`) before its results were computed; see `research/AMENDMENTS.md`.

| Analysis | Plan | Scripts | Results and log |
|---|---|---|---|
| JARVIS-DFT ε(ω) spectra: f-sum test, per-entry spread factor, decomposition of the response | A-37 | `scripts/spectra/` | `results/revision/spectra/LOG.md` |
| Expanded experimental set (121 crystals) | A-38, A-38a | `scripts/expt2/` | `results/revision/experiment/LOG.md` |
| Measured pressure and temperature coefficients (empirical within-crystal slope) | A-39 | `scripts/empirical/` | `results/revision/empirical/LOG.md`; sources in `results/revision/empirical/data/sources.csv` |
| DFT strain series design and pilot (GPAW TB09, n = 5 completed crystals) | A-36, A-40, A-40a | `scripts/strain/` | `results/revision/strain/LOG.md` |
| Local-field (RPA) benchmark scripts (not yet run) | A-36 | `scripts/rpa/` | `results/revision/rpa/LOG.md` |
| HPC job scripts: 50/100-crystal strain series, HSE06 and BSE subsets | A-36 | `hpc/` (see `hpc/README.md`) | — |

Third-party source files for the experimental set and the empirical coefficients are not redistributed; `data/raw/README.md` and the source tables give their DOIs and URLs. Absolute local paths in run logs were replaced by relative paths or placeholders.

## Internal files not included

Some documents cite `provenance/` (decision and tool logs) or `paperorchestra/` (manuscript drafting
workspace). These are internal working files and are not part of this release; they are available from the
corresponding author on request. Everything needed to reproduce the numbers is included here.

## Repository layout

```
config/study_config.json      seed, bootstrap sizes, input paths and SHA-256 checksums, output folders
src/pennresp/                 analysis package: JARVIS parsing (jarvis), formulas (physics, chem), estimators and
                              resampling (stats), controls PC1/PC2 (controls), hypotheses and sensitivity analyses
                              (analysis), experimental arm (rii, experimental), frozen constants (constants)
tests/test_formulas.py        19 unit tests of the formulas, estimators and parsers
scripts/
  fetch_data.sh               downloads the raw inputs and checks their SHA-256 checksums
  run_pipeline.py             confirmatory pipeline, steps 00–08 -> results/raw/run_<UTC>/
  exploratory_experimental.py post-hoc experimental-arm variants E1–E4 (A-22, A-23)
  exploratory_h2_h5.py        post-hoc X1–X3: δ variants, like-for-like H5, offset model (A-24)
  posthoc_v1_2.py             post-hoc robustness analyses (a)–(g) (A-28 to A-34)
  pilot_synthetic.py          pilot and PC1 diagnostic on synthetic data
  collate_results.py          run folders -> results/tables, results/figure_source_data, results/key_numbers.json
  audit/independent_check.py  first independent check (standard library only) -> results/tables/independent_check.csv
  audit/check_log_numbers.py  checks that every decimal in a Markdown file occurs in the result files
  verify/                     independent re-implementation (does not import src/), comparison and code-audit checks
  figures/                    one script per figure; each reads only results/figure_source_data/<name>.csv
  probe/                      data-access probes cited in research/DATA_ACCESS_AUDIT.md (non-confirmatory)
research/                     frozen v1.0 protocol (hashes in FREEZE_HASHES.txt) and AMENDMENTS.md
review/INDEPENDENT_VERIFICATION.md  independent re-implementation and code audit (v1.2)
results/
  PRIMARY_RUN.json            which run folders are the published ones
  key_numbers.json            905 values quoted in the paper, each with its source file
  tables/  figure_source_data/  figures/   (PDF and 300-dpi PNG)
  raw/                        published run folders (see below)
  *.md, CLAIM_EVIDENCE_MATRIX.csv  summaries: results, robustness, validation, falsification, limitations
  calibrated_bands.json (+ .sha256)  calibrated L1–L3 bands, frozen before the confirmatory analysis
logs/                         logs of the two published pipeline runs
data/raw/                     raw inputs (only the 37 KB Matbench file is tracked; see data/raw/README.md)
```

Published run folders in `results/raw/` (all v1.2, 2026-12-01 UTC):

| Folder | Content |
|---|---|
| `run_20261201T022312Z` | primary run (H1–H5, controls, sensitivity) |
| `run_20261201T022312Z_v1_0_literal` | same code with the experimental arm as literally frozen in v1.0 (`rii_integrity_fixes_v1_1: false`) |
| `exploratory_experimental_20261201T022427Z` | post-hoc experimental-arm variants |
| `exploratory_h2_h5_20261201T022516Z` | post-hoc X1–X3 |
| `posthoc_v1_2_20261201T022747Z` | post-hoc robustness analyses; source data of Fig. S5 |
| `verify_20261201T022701Z` | independent re-implementation and code-audit output |
| `pilot_20261130T220211Z` | synthetic pilot (PC1 diagnostic) |

The superseded v1.1 folders listed under `superseded_v1_1` in `results/PRIMARY_RUN.json` are not included (about
6 MB each). The values that changed between v1.1 and v1.2 are listed in
`results/tables/v1_2_changed_key_numbers.csv`. 19 of 905 values changed at the third decimal, and no decision
changed.

## Reproducing the results

Requirements: Python 3.13 (tested with 3.13.5 on macOS 26, Apple M4, 10 cores, 16 GB RAM), `curl` and `shasum`
(used by the fetch script and by the pipeline's hash check). Run everything from the repository root.

```sh
# 1. Environment (python must be Python 3.13)
python -m venv .venv && .venv/bin/pip install -r requirements.txt

# 2. Raw data: about 61 MB downloaded; all three SHA-256 checksums are verified
sh scripts/fetch_data.sh

# 3. Unit tests (19 tests)
.venv/bin/python -I -m unittest discover -s tests

# 4. Confirmatory pipeline (about 2 minutes on an Apple M4) -> new folder results/raw/run_<UTC>
.venv/bin/python -I scripts/run_pipeline.py
RUN=results/raw/run_<UTC>          # the folder printed on the first line of the output

# 5. Exploratory and post-hoc analyses, pilot (each writes a new results/raw/<name>_<UTC>/ folder)
.venv/bin/python -I scripts/exploratory_experimental.py $RUN
.venv/bin/python -I scripts/exploratory_h2_h5.py $RUN
.venv/bin/python -I scripts/posthoc_v1_2.py $RUN
.venv/bin/python -I scripts/pilot_synthetic.py

# 6. Independent checks
.venv/bin/python -I scripts/audit/independent_check.py $RUN > results/tables/independent_check.csv
.venv/bin/python -I scripts/verify/independent_check.py $RUN              # -> results/raw/verify_<UTC>
VER=results/raw/verify_<UTC>
.venv/bin/python -I scripts/verify/compare_independent.py $VER $RUN
.venv/bin/python -I scripts/verify/code_audit_checks.py $RUN $VER
```

To regenerate the v1.0-literal experimental arm, set `"rii_integrity_fixes_v1_1": false` in
`config/study_config.json`, run step 4 again, then set the flag back to `true`. The published folder of that run
was renamed with the suffix `_v1_0_literal`.

To rebuild the tables, key numbers and figures from your own runs, point the entries of
`results/PRIMARY_RUN.json` (`primary_run`, `v1_0_literal_run`, `exploratory_experimental`, `exploratory_h2_h5`,
`pilot`) at the new folders, then run:

```sh
.venv/bin/python -I scripts/collate_results.py      # rewrites results/tables, results/figure_source_data, results/key_numbers.json
cp results/raw/posthoc_v1_2_<UTC>/figS5_posthoc.csv results/figure_source_data/
for f in scripts/figures/fig*.py; do .venv/bin/python -I "$f"; done
```

Expected result: all 905 values in `results/key_numbers.json`, and every table and figure source file, are the
same as the published ones. Only the `source` paths, timestamps and run-folder names differ. One exception is
documented: a few experimental-arm values can differ in the last bit (at most about 10⁻¹⁵) because biaxial pages
are averaged by iterating over a Python set, whose order depends on the hash seed (amendment A-27). The whole
sequence above takes about 10 minutes on an Apple M4. New run folders and logs are ignored by git, so
`git status` and `git diff` show only the files the collation rewrote.

Two files in the published folders are not written by the scripts. `results/tables/v1_2_changed_key_numbers.csv`
compares v1.1 with v1.2. `posthoc_v1_2_20261201T022747Z/d_g_observed_noise_and_spectra_check.csv` is a tabular
extract of sections (d) and (g) of `posthoc_summary.json` in the same folder. The protocol files can be checked
against their freeze hashes with `cd research && shasum -a 256 -c FREEZE_HASHES.txt`.

## Figures and tables

`RUN` = `results/raw/run_20261201T022312Z`; `PH` = `results/raw/posthoc_v1_2_20261201T022747Z`. Each figure script
reads only `results/figure_source_data/<name>.csv` and writes `results/figures/<name>.pdf` and `.png`. Figure source
data are written by `scripts/collate_results.py` from the run folders, except Fig. S5, whose source data come from
`scripts/posthoc_v1_2.py`.

| Item | Content | Script | Output (and source data) |
|---|---|---|---|
| Fig. 1 | material set: inclusion flow, distributions of E_g,O, Δ, ε̄_O | `scripts/figures/fig1_dataset.py` | `results/figures/fig1_dataset.{pdf,png}` (`results/figure_source_data/fig1_dataset.csv`) |
| Fig. 2 | H1: y vs u, exponent by quintile, PC2 spread factor | `scripts/figures/fig2_h1.py` | `results/figures/fig2_h1.*` (`fig2_h1.csv`) |
| Fig. 3 | forest plot of p_eff across sensitivity analyses and subsets | `scripts/figures/fig3_forest.py` | `results/figures/fig3_forest.*` (`fig3_forest.csv`) |
| Fig. 4 | H2: within vs between slopes | `scripts/figures/fig4_h2.py` | `results/figures/fig4_h2.*` (`fig4_h2.csv`) |
| Fig. 5 | H3: super-Mossian test | `scripts/figures/fig5_h3.py` | `results/figures/fig5_h3.*` (`fig5_h3.csv`) |
| Fig. 6 | H5: transfer to measured refractive indices | `scripts/figures/fig6_h5.py` | `results/figures/fig6_h5.*` (`fig6_h5.csv`) |
| Fig. S1 | controls NC1, NC2, PC1 and PC1 diagnostic | `scripts/figures/figS1_controls.py` | `results/figures/figS1_controls.*` (`figS1_controls.csv`) |
| Fig. S2 | residual diagnostics of the primary fit | `scripts/figures/figS2_h1_diagnostics.py` | `results/figures/figS2_h1_diagnostics.*` (`figS2_h1_diagnostics.csv`) |
| Fig. S3 | experimental-arm variants (v1.0, v1.1, E1–E3) | `scripts/figures/figS3_h5_variants.py` | `results/figures/figS3_h5_variants.*` (`figS3_h5_variants.csv`) |
| Fig. S4 | heterogeneity by family and crystal system | `scripts/figures/figS4_heterogeneity.py` | `results/figures/figS4_heterogeneity.*` (`figS4_heterogeneity.csv`) |
| Fig. S5 | post-hoc: placebo set, quintile fits with intercept, shared-input simulation | `scripts/posthoc_v1_2.py`, then `scripts/figures/figS5_posthoc.py` | `results/figures/figS5_posthoc.*` (`figS5_posthoc.csv`, copied from `PH/figS5_posthoc.csv`) |
| Table 1 | characteristics of the material sets | `scripts/collate_results.py` (from `RUN/01_build/analysis_table.csv.gz`) | `results/tables/dataset_characteristics.csv` |
| Table 2 | hypothesis tests H1–H5 | `scripts/run_pipeline.py` steps 04–08, then `scripts/collate_results.py` | `results/tables/table2_hypothesis_tests.csv` (`RUN/08_summary/decisions.json`) |
| Table S1 | positive and negative controls | `scripts/run_pipeline.py` steps 02, 03, 07 and `scripts/pilot_synthetic.py`, then `collate_results.py` | `results/tables/controls.csv`, `results/tables/pc1_diagnostic_SYNTHETIC.csv` |
| Table S2 | sensitivity analyses S1–S13 | `scripts/run_pipeline.py` step 07, then `collate_results.py` | `results/tables/sensitivity_S1_S13.csv` (`RUN/07_nc1_sensitivity/sensitivity.csv`) |
| Table S3 | experimental arm: predictors of measured n and analysis variants | `scripts/run_pipeline.py` step 06 and `scripts/exploratory_experimental.py`, then `collate_results.py` | `results/tables/baselines_mdare.csv`, `results/tables/exploratory_h5_variants.csv`, `results/tables/h5_v1_0_vs_v1_1.csv` |
| Table S4 | post-hoc within/between difference δ by subset and level | `scripts/exploratory_h2_h5.py`, then `collate_results.py` | `results/tables/exploratory_x1_delta_variants.csv` |
| Table S5 | post-hoc offset model by chemical family in P_L | `scripts/exploratory_h2_h5.py`, then `collate_results.py` | `results/tables/exploratory_x3_offset_model_by_family_P_L.csv` |

Supplementary table numbers follow the current manuscript draft. Other tables in `results/tables/` include the
inclusion flow (`inclusion_flow.csv`), secondary estimates (`secondary_estimates.csv`), S12 heterogeneity
(`heterogeneity_S12.csv`), the matched experimental crystals (`experimental_matches.csv`, and
`experimental_matches_v1_0_literal.csv` for the v1.0-literal arm) and the independent checks
(`independent_check.csv`; v1.2 comparison in `results/raw/verify_20261201T022701Z/comparison.csv`).

## Data sources and licences

| Source | Version / identifier | Licence | Use |
|---|---|---|---|
| JARVIS-DFT 3D | `jdft_3d-9-24-2025.json.zip`, figshare doi:[10.6084/m9.figshare.6815699](https://doi.org/10.6084/m9.figshare.6815699) (file 64391379) | CC BY 4.0 | OptB88vdW and TB-mBJ gaps and permittivity tensors; DFPT electronic permittivities |
| refractiveindex.info database | github.com/polyanskiy/refractiveindex.info-database, commit e6d15e3 (`e6d15e364f70de1cad8a96a20f75689f2fba8b21`) | CC0 1.0 | measured n(λ) of crystals |
| Matbench `matbench_expt_gap` | v0.1 (data of Zhuo, Mansouri Tehrani and Brgoch 2018) | MIT | experimental band gaps (included in `data/raw/`) |

The code is released under the MIT licence (`LICENSE`). The derived data, results, protocol documents and
figures are released under CC BY 4.0, the licence of JARVIS-DFT (`DATA_LICENSE.md`, which also gives the
attribution text for each source).

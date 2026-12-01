# Data access audit (Phase VII)

Probed 2026-11-30 21:12–21:40 UTC. Probing was restricted to headers, field names, non-missing counts and inclusion-flow counts (scripts `scripts/probe/probe_jarvis_fields.py`, `scripts/probe/probe_feasibility_counts.py`; output `logs/probe_feasibility_counts.txt`). **No statistic relating permittivity to band gap (the confirmatory outcome) was computed or looked at.** Permittivity values were touched only for the validity screen 1 < ε < 100 when counting eligible units. Python reading downloaded files was run with `python3 -I` from `scripts/`, never from inside a data folder.

## Source 1 — JARVIS-DFT 3D (primary)
| Item | Value |
|---|---|
| Dataset | JARVIS-DFT 3D dataset (jdft_3d.json), figshare article 6815699, DOI 10.6084/m9.figshare.6815699 (DataCite record checked; version 11 modified 2026-05-09) |
| File | `jdft_3d-9-24-2025.json.zip`, figshare file id 64391379, URL https://ndownloader.figshare.com/files/64391379 |
| Size / checksums | 48,447,610 B zip (254,061,560 B JSON inside); MD5 c3179161ef0d029cf1fa70da463aac6e (matches figshare `computed_md5`); SHA-256 f9e0a3309f0000d5de1ec9e49c93963109ea45e63f451103f8f6595d2eabf7f5 |
| Licence | CC BY 4.0 (figshare and DataCite). JARVIS-tools code: NIST public-domain notice. Attribution: Choudhary et al. 2018 (doi:10.1038/sdata.2018.82) and 2020 (doi:10.1038/s41524-020-00440-1). |
| Access | Public HTTPS, no key |
| Entries | 93,902 |
| Fields needed and presence (non-missing) | `optb88vdw_bandgap` 93,902; `mbj_bandgap` 21,559; `epsx/epsy/epsz` 60,354; `mepsx/mepsy/mepsz` 19,834; joint OPT+MBJ gaps and both ε tensors 18,504; `dfpt_piezo_max_dielectric_electronic` 4,809; `hse_gap` 56 (unusable); `atoms` (lattice_mat, coords, elements) 93,902; `formula`, `spg_number`, `dimensionality`, `magmom_outcar`, `icsd`, `formation_energy_peratom`, `ehull`, `jid` present |
| Field caveats | `ehull` values are implausibly large (median 1.45 eV/atom in the paired set) → **not used**; `dimensionality` classes include "intercalated ion" (7,677 paired entries) which are 3D crystals → included with "3D-bulk"; MBJ fields stored as strings ("na" when missing) |
| Method facts (PMC5944908) | ε from interband IPA spectra without local-field effects; no intraband term; broadening 0.1; MBJ on OPT-relaxed structures |
| Inclusion-flow counts (exposure filters + validity only) | paired 18,504 → 3D crystal 16,091 → non-magnetic (|magmom_outcar| < 0.05 μB) 13,280 → no f-block 10,726 → OPT gap ≥ 0.1 eV 4,785 → MBJ−OPT ≥ 0.05 eV 4,582 → 1 < ε < 100 4,567 (**primary population**, 3,313 distinct reduced formulas). Light-element subset (all elements in H, Li, Be, B, C, N, O, F, Na, Mg, Al, Si, P, S, Cl, K, Ca): **861** materials (463 formulas). ICSD-tagged subset: 2,445. |

## Source 2 — refractiveindex.info database (experimental validation)
| Item | Value |
|---|---|
| Repository | github.com/polyanskiy/refractiveindex.info-database, commit **e6d15e364f70de1cad8a96a20f75689f2fba8b21** (main, pushed 2026-11-30) |
| File | tarball `rii-db-e6d15e3….tar.gz`, 12,572,732 B, SHA-256 fcfe11b5e12a7e6a9c82566027c6e4cc2b8011c1c06cf66959f8b4c5154b5c3d; 4,184 YAML files |
| Licence | CC0 1.0 (database/doc/permission.txt: "in the public domain … CC0 1.0 Universal") |
| Fields | per page: REFERENCES, COMMENTS (temperature, polymorph, film/bulk), DATA (tabulated nk/n or dispersion formula with coefficients and wavelength range) ; catalogue `database/catalog-nk.yml` with BOOK/PAGE/DIVIDER structure |
| Coverage | 256 "main" books; 232 with ≥1 page outside film/amorphous/liquid/gas/nanoparticle/2D/model dividers; 230 parsable formulas |
| Overlap | 96 reduced formulas overlap the JARVIS primary population; 29 of these also have a positive experimental gap in Matbench expt_gap; 10 light-element |
| Caveats | polymorph identity must be inferred from book/page/divider text; temperature varies by page; some pages are fits, some tabulations |

## Source 3 — Matbench `matbench_expt_gap` (experimental gaps, sensitivity validation)
| Item | Value |
|---|---|
| URL | https://ml.materialsproject.org/projects/matbench_expt_gap.json.gz (Matbench v0.1) |
| Size / checksum | 37,200 B; SHA-256 783e7d1461eb83b00b2f2942da4b95fda5e58a0d1ae26b581c24cf8a82ca75b2 (server `last-modified` equals fetch time, so the file may be regenerated; keep the local copy and checksum) |
| Licence | Matbench repository MIT (GitHub API); underlying data from Zhuo, Mansouri Tehrani & Brgoch 2018 (doi:10.1021/acs.jpclett.8b00124) — attribute both |
| Fields | `composition`, `gap expt` (eV); 4,604 rows |
| Caveats | composition only (no polymorph); mixture of optical and fundamental gaps |

## Sources checked but not used
- SciGlass (drcassar/SciGlass plain-text fork, Zenodo 10.5281/zenodo.8287159; ODbL text in LICENSE; GitHub metadata says MIT): fields `nd300`, `dnfc300`, `nud300`, `eps730` verified in `data/raw/sciglass_probe/` (3 small CSVs, 42 KB). Relevant to runner-up R2-2 only.
- SuperCon2 (NIMS MDR, DOI 10.48505/nims.3735, CC BY 4.0 per DataCite; 14.6 MB CSV): not downloaded.
- Materials Project API (requires key; none available) — not used.

## Totals
Downloads so far: ~61 MB (+42 KB probe). Expected total for the confirmatory run: the same files (no further downloads). Raw files remain in `data/raw/<source>/` until the confirmatory run finishes; afterwards delete them, keeping checksums and `scripts/fetch_data.sh` (re-fetch) per the user's small-footprint rule.

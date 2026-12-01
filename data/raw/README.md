# Raw data

The two large raw inputs are not stored in this repository. To download them and check their SHA-256 checksums,
run:

    sh scripts/fetch_data.sh

| Source | File | Size | SHA-256 | Licence |
|---|---|---|---|---|
| JARVIS-DFT 3D (figshare, doi:10.6084/m9.figshare.6815699, file 64391379) | `jarvis_dft3d/jdft_3d-9-24-2025.json.zip` | 48 MB | `f9e0a3309f0000d5de1ec9e49c93963109ea45e63f451103f8f6595d2eabf7f5` | CC BY 4.0 |
| refractiveindex.info database, commit e6d15e364f70de1cad8a96a20f75689f2fba8b21 | `refractiveindex_info/rii-db-e6d15e364f70de1cad8a96a20f75689f2fba8b21.tar.gz` | 12.6 MB | `fcfe11b5e12a7e6a9c82566027c6e4cc2b8011c1c06cf66959f8b4c5154b5c3d` | CC0 1.0 |
| Matbench `matbench_expt_gap` v0.1 (included) | `matbench_expt_gap/matbench_expt_gap.json.gz` | 37 KB | `783e7d1461eb83b00b2f2942da4b95fda5e58a0d1ae26b581c24cf8a82ca75b2` | MIT |

The Matbench file is included because the server may regenerate it. The copy here is the reference copy.
`fetch_data.sh` downloads it only if it is missing or its checksum does not match.

The same checksums are in `config/study_config.json`. The pipeline checks them before every run and stops if
one does not match. Provenance and field-level checks are in `research/DATA_ACCESS_AUDIT.md`. Licence and
attribution text are in `DATA_LICENSE.md`.

The 42 KB SciGlass access probe (`data/raw/sciglass_probe/`, mentioned in `research/DATA_ACCESS_AUDIT.md`) was
not used in any analysis and is not included.

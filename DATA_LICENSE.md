# Data licence

## What this covers

The code in `src/`, `scripts/` and `tests/` is released under the MIT licence (see `LICENSE`).

Everything else that this project produced is released under the
[Creative Commons Attribution 4.0 International licence (CC BY 4.0)](https://creativecommons.org/licenses/by/4.0/).
This covers the derived data and results in `results/` (run outputs in `results/raw/`, tables, figure source data,
figures and `key_numbers.json`), the protocol and amendment documents in `research/`, the verification report in
`review/` and the run logs in `logs/`.

CC BY 4.0 is the licence of the main input, the JARVIS-DFT 3D dataset. Most derived files contain values computed
from it, so they carry the same terms. Copyright (c) 2026 Aneesh Karavadi, Ryan Laiju Samuel, Soham Padalkar,
Ridham Babel, Varish Adudodla and Anish Boddu.

Please cite the paper (see `CITATION.cff`). If you reuse the derived data, please also credit the upstream
sources below.

## Third-party inputs

The repository does not contain the JARVIS-DFT or refractiveindex.info files. `scripts/fetch_data.sh` downloads
them from their original locations and checks their SHA-256 checksums. The Matbench file is included and keeps
its original MIT licence; it is not relicensed here.

### JARVIS-DFT 3D (CC BY 4.0)
- File: `jdft_3d-9-24-2025.json.zip` (figshare file 64391379), 93,902 entries.
- DOI: [10.6084/m9.figshare.6815699](https://doi.org/10.6084/m9.figshare.6815699)
- Licence: CC BY 4.0.
- Attribution: *Contains data from the JARVIS-DFT database (National Institute of Standards and Technology),
  K. Choudhary et al., used under CC BY 4.0.* Please cite:
  - K. Choudhary et al., "The joint automated repository for various integrated simulations (JARVIS) for
    data-driven materials design", *npj Computational Materials* 6 (2020),
    doi:[10.1038/s41524-020-00440-1](https://doi.org/10.1038/s41524-020-00440-1).
  - K. Choudhary et al., "Computational screening of high-performance optoelectronic materials using OptB88vdW
    and TB-mBJ formalisms", *Scientific Data* 5 (2018),
    doi:[10.1038/sdata.2018.82](https://doi.org/10.1038/sdata.2018.82).
- Changes: entries were filtered, paired and transformed as described in `research/` and
  `research/AMENDMENTS.md`. The derived values are computed quantities, not measurements.

### refractiveindex.info database (CC0 1.0)
- Repository: github.com/polyanskiy/refractiveindex.info-database, commit `e6d15e364f70de1cad8a96a20f75689f2fba8b21`
  (short `e6d15e3`).
- Licence: CC0 1.0 Universal (public-domain dedication). Attribution is not legally required but is requested.
- Attribution: *Experimental refractive-index data from the refractiveindex.info database (M. Polyanskiy),
  commit e6d15e3.* Please cite M. Polyanskiy, "Refractiveindex.info database of optical constants",
  *Scientific Data* 11 (2024), doi:[10.1038/s41597-023-02898-2](https://doi.org/10.1038/s41597-023-02898-2),
  and the primary measurement references listed on each page used (the matched pages are listed in
  `results/raw/run_20261201T022312Z/06_experimental_h5/`).

### Matbench `matbench_expt_gap` v0.1 (MIT)
- File: `data/raw/matbench_expt_gap/matbench_expt_gap.json.gz` (included, 37 KB, SHA-256
  `783e7d1461eb83b00b2f2942da4b95fda5e58a0d1ae26b581c24cf8a82ca75b2`), from
  https://ml.materialsproject.org/projects/matbench_expt_gap.json.gz.
- Licence: MIT (Matbench). The copyright notice and permission notice of the MIT licence apply to this file.
- Attribution: *Experimental band gaps from Matbench (A. Dunn et al.), data of Y. Zhuo, A. Mansouri Tehrani and
  J. Brgoch.* Please cite:
  - A. Dunn, Q. Wang, A. Ganose, D. Dopp and A. Jain, "Benchmarking materials property prediction methods: the
    Matbench test set and Automatminer reference algorithm", *npj Computational Materials* 6 (2020),
    doi:[10.1038/s41524-020-00406-3](https://doi.org/10.1038/s41524-020-00406-3).
  - Y. Zhuo, A. Mansouri Tehrani and J. Brgoch, "Predicting the band gaps of inorganic solids by machine
    learning", *Journal of Physical Chemistry Letters* 9, 1668–1673 (2018),
    doi:[10.1021/acs.jpclett.8b00124](https://doi.org/10.1021/acs.jpclett.8b00124).

## Synthetic data

Files whose names contain `SYNTHETIC` hold simulated values used to calibrate and check the method (positive
controls, the pilot and the post-hoc noise simulation). They are not measurements or database values.

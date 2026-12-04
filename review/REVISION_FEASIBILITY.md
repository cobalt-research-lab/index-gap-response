# Revision feasibility: new first-principles calculations

**Date:** 2026-12-01. **Scope:** feasibility only. Nothing here changes the frozen study, and no number here enters the paper.
**Machine:** Apple M4, 10 cores, 16 GB RAM, macOS. No VASP licence.

**Labels.**
- *Measured* means timed or computed in this session. Timings come from single-threaded processes (`OPENBLAS_NUM_THREADS=1`), with 6–10 such jobs running at once on the 10 cores, so each timing includes some memory-bandwidth contention.
- *Estimate* means extrapolated and labelled as such.

Scratch downloads were deleted afterwards. The 220 MB GPAW test env was kept because it is under the limit (§6).

## 0. Summary

| Plan item | Verdict | Basis |
|---|---|---|
| 1. Strain series, TB09, 50–100 crystals | **Local-feasible for about 50 small cells; HPC preferable for 100** | **Measured:** 1–4 single-core minutes per converged 2-atom strain point in GPAW. **Estimate:** 150–900 core-h for 100 crystals × 9 states. |
| 1. HSE06 subset | **HPC-needed** | not measured; about 10³–10⁴ core-h (estimate) |
| 2. JARVIS spectra (f-sum, c, split) | **Local-feasible**; needs approval for a cumulative download of about 0.9–1.0 GB | Both levels exist as raw VASP files for 75% of P_L and 77% of P_all; 3 entries were checked. |
| 2. More-empty-band reruns | Not possible on JARVIS (VASP); **local substitute** in GPAW plus f-sum diagnostics | **Measured:** 36→72 bands changed ε by +0.015% (Si) and +0.29% (MgO) |
| 3. RPA local fields, 10–20 crystals | **Local-feasible** | **Measured:** seconds per 2-atom cell on top of the bands; −6 to −8% in ε |
| 3. DFPT ε∞ | Needs QE (install above 300 MB) or HPC | — |
| 3. BSE | **HPC-needed** for converged values; locally only toy settings or the BSE–RPA correction | **Measured** (Si, toy settings) |
| 4. Experimental expansion | **Local, no compute**; 49 → about 300–500 crystals (estimate) | Shannon et al. 2017 xlsx (0.75 MB, "not copyrightable") plus the 2002 n∞ tables |

**Recommended stack.**
- GPAW 26.11.0 built from source against libxc 7.0.0 in an isolated uv venv. It takes 220 MB installed, needs no MPI, and has TB09, IPA, local-field RPA and BSE in one code.
- The JARVIS raw LOPTICS files for item 2.
- VASP or QE/Yambo on HPC only for HSE06 or production BSE.

**Main scientific findings of the feasibility checks.** They come from 3 JARVIS entries and 2 GPAW crystals, and are illustrative only.
- The OptB88vdW→TB-mBJ change conserves the f-sum to ≤ 2%, and essentially all of y is a transition-energy effect.
- c from real spectra is 1.13–1.21 (window E_g–30 eV) or 1.30–1.72 (full grid), above the synthetic calibration (median 1.12). This bears directly on the inconclusive H1.
- Hydrostatic strain moves ħω_p together with E_g, and in Si it moves the indirect gap opposite to the optical transitions. The strain design must be fixed before computing.

---

## 1. Task A: JARVIS frequency-dependent spectra

### 1.1 Where they are

| Route | What it is | Coverage of the study populations | Size | Licence / limits |
|---|---|---|---|---|
| **figshare "JARVIS-DFT-Raw-files"** (article 13154159, doi:10.6084/m9.figshare.13154159). Index file `figshare_data-10-28-2020.json` (figshare file 25295732; 6.0 MB zipped, 37 MB JSON). jarvis-tools reads it as `jarvis.db.figshare.data("raw_files")` (`jarvis/db/figshare.py`, key `raw_files`, master branch). | The index maps keys to lists of per-entry zips (name `JVASP-n.zip`, `download_url`, `size`, `md5`). Relevant keys: **`OPT-LOPTICS`** (34,466 zips, OptB88vdW LOPTICS run) and **`TBMBJ`** (16,474 zips, TB-mBJ LOPTICS run). Other keys: `DFPT` (5,000), `OPT-Bandst`, `DFT-SCF`, `FD-ELAST`, `WANN`, `STM`, `CFID`. Each zip holds `INCAR, POSCAR, CONTCAR, KPOINTS, OUTCAR, vasprun.xml`. | Both levels available for **3,452 / 4,468 of P_all (77%)**, **642 / 861 of P_L (75%)** and 62 / 82 of the placebo set. DFPT zips: 1,624 (P_all), 341 (P_L). | **Measured from the index:**<br>• OPT zips: median 1.84 MB (p10 0.73, p90 5.36), 89.1 GB in all.<br>• TBMBJ zips: median 2.53 MB (p10 0.70, p90 8.73), 65.3 GB in all.<br>• Per OPT+MBJ pair: P_L median 2.61 MB, mean 2.92 MB; P_all median 3.03, mean 3.39 MB.<br>• Unzipped, the six sample zips held 3.4–13.9 MB each, mostly vasprun.xml. | CC BY 4.0 (figshare API). figshare docs ("Rate limiting"): "We do not have automatic rate limiting in place for API requests"; they ask for about 1 request per second. MD5 checksums are in the index; all 6 downloads verified. |
| **Per-entry XML page**, `https://www.ctcms.nist.gov/~knc6/static/JARVIS-DFT/<JID>.xml`. This is the page behind jarvis.nist.gov; the `jarvis.nist.gov/...` URLs returned HTTP 502 today. | One XML document per entry. It contains `<main_optics_semilocal>` and `<main_optics_mbj>`, each with:<br>• `energies`;<br>• `real_1..6` and `imag_1..6` (xx, yy, zz, xy, yz, zx);<br>• `loptics_dielectric_constant`;<br>• `opto_dir_gap`, `opto_indir_gap`.<br>Values are comma-separated with 4 decimals. The page also holds band structures, DOS, elastic, phonon and HSE/PBE0 band blocks. | HEAD requests returned 200 for entries that have **no** raw zip (JVASP-91933, -118634, -135775), so coverage may be wider. Whether those pages contain optics blocks is **not verified**: only one page (Si) was downloaded, within the 3-entry limit. | 2.84 MB per page (Si, uncompressed, all properties). For 300 entries ≈ 0.85 GB transferred (**estimate**). Licence and rate limits are not stated on the page (**unverified**); it is a NIST web server. |
| figshare optics datasets | No separate per-entry spectra dataset was found. `dft_3d` (`jdft_3d-9-24-2025`) holds only the static `epsx/y/z` and `mepsx/y/z` tensors. | — | — | — |

**Format of the raw `vasprun.xml`.**
- There is one `<dielectricfunction>` block per run, with `<imag>` and `<real>` arrays.
- Each row is (E, xx, yy, zz, xy, yz, zx).
- The grid has **NEDOS = 5,000** points, uniform from 0 to an entry-dependent maximum. In the sample it ran from 0 to 63–152 eV, with ΔE = 0.013–0.030 eV.
- Settings read from the six OUTCAR/INCAR files:
  - CSHIFT = 0.1 and LRPA = F (independent-particle, no local fields).
  - VASP 5.3.3 for the OPT runs of MgO and C (2016); VASP 5.4.1 for the rest (2017).
  - The TB-mBJ runs use ISYM = 0 and the same Γ-centred meshes as OPT: Si 11³, MgO 8³, C 12³.
  - The self-consistent CMBJ was 1.0606 for Si and 1.0908 for C; for MgO it was not printed in the lines checked.
- **NBANDS = 36 in all six runs**, OPT and MBJ alike. For these 2-atom cells that is 4.5–9 times the number of occupied bands, not 3×. For larger cells the 3× rule applies, so truncation is a cell-size-dependent question.

### 1.2 Checks on three light-element entries (measured)

Downloads: OPT and TB-mBJ zips for **Si (JVASP-1002), MgO (JVASP-116, rock-salt) and diamond C (JVASP-91)**, 3.66 MB in all, plus the Si XML page (2.84 MB). Each "dft_3d" value below is the release value, as stored in the frozen analysis table (`results/raw/run_20261201T022312Z/01_build/analysis_table.csv.gz`).

| Level | Entry | ε₁ first grid point (xx, yy, zz) | dft_3d ε | KK (2/π)∫ε₂/ω, no broadening | ∫ωε₂dω (eV²) | ratio to (π/2)ħ²ω_p², convention-A N_v | 95% of the f-sum reached by | c (full grid) | c (E_g ≤ E ≤ 30 eV) |
|---|---|---|---|---|---|---|---|---|---|
| OPT | Si | 13.4865 | 13.4865 | 13.4857 | 380.9 | 0.911 | 17.0 eV | 1.405 | 1.209 |
| MBJ | Si | 10.7447 | **10.7410** | 10.7442 | 388.1 | 0.928 | 17.7 eV | 1.354 | 1.173 |
| OPT | MgO | 3.1004 | 3.1004 | 3.1003 | 1121.7 | 1.223 (0.699 with NELECT = 14, Mg_pv) | 96.5 eV | 1.716 | 1.183 |
| MBJ | MgO | 2.5412 | 2.5412 | 2.5411 | 1120.5 | 1.222 (0.698) | 101.1 eV | 1.579 | 1.139 |
| OPT | C | 5.7467 | 5.7467 | 5.7466 | 1464.7 | 0.963 | 65.1 eV | 1.353 | 1.156 |
| MBJ | C | 5.3186 | 5.3186 | 5.3186 | 1472.8 | 0.969 | 64.3 eV | 1.300 | 1.125 |

**Findings.**

1. **Static values.** The first grid point reproduces `epsx/mepsx` exactly in 5 of 6 cases.
   - The exception is the Si TB-mBJ zip (2017 run): 10.7447 against the release value 10.7410 (+0.03%).
   - The Si **XML page** gives exactly 10.7410 at the MBJ level. Its ε₂ differs from the zip by at most 0.066 (peak 35.9), so the release and the XML page reflect a slightly different (re)run from the one archived in the raw zip.
   - For OPT, the XML page and the zip agree to 4 decimals.
   - Consequence: the raw zips are not guaranteed to be the exact source of every 2025 release value. The analysis should pair zip spectra with release scalars only after checking ε₁(0) per entry and flagging mismatches above, say, 0.1%.
2. **Kramers–Kronig.** Without broadening, (2/π)∫ε₂/ω dω reproduces ε₁(0) to ≤ 0.008 (≤ 0.06%) in all six spectra. Including the 0.1 eV complex shift in the transform lowers Si OPT to 13.4585 (−0.2%). The tabulated ε₁ is therefore consistent with an unbroadened static transform of the tabulated ε₂, and a static ε computed from the spectra is accurate enough for the study.
3. **f-sum at both levels.** The ratio ∫ωε₂dω (MBJ/OPT) is **1.019 (Si), 0.999 (MgO), 1.006 (C)**: oscillator strength is conserved to ≤ 2% between the two local potentials. This is the L2 premise, directly checked.
   - Against (π/2)ω_p² with the paper's convention-A valence count, the sum reaches 0.91–0.97 for Si and C. The shortfall is a truncation diagnostic: 36 bands and a finite energy window.
   - For MgO it overshoots (1.22), because the Mg_pv PAW dataset puts the Mg 2p semicore states (NELECT = 14 against N_v = 8) into the spectrum near 50–100 eV.
   - Per-entry f-sum ratios therefore need the PAW electron count, not convention A, as reference.
4. **Exact split of y into transition-energy and matrix-element parts.** Write (ε−1) ∝ F·⟨E⁻²⟩_f, where F = ∫Eε₂dE is the oscillator strength and the f-weight is Eε₂. Then y = ln(F_O/F_M) + ln(⟨E⁻²⟩_O/⟨E⁻²⟩_M), exactly.

   | | y | oscillator-strength part | transition-energy part | rigid-shift prediction L1 / L2 / L3 (OPT spectrum shifted by Δ) |
   |---|---|---|---|---|
   | Si | 0.248 | −0.019 | 0.267 | 0.143 / 0.281 / 0.416 |
   | MgO | 0.310 | +0.001 | 0.309 | 0.136 / 0.267 / 0.396 |
   | C | 0.095 | −0.006 | 0.100 | 0.052 / 0.103 / 0.154 |

   In all three, essentially all of y comes from transition energies. Si and C sit close to the rigid-shift L2 value. In MgO the actual y exceeds the L2 rigid-shift value: the mean transition energy moves by more than the band-gap change (κ > 1 in the paper's notation).
5. **c from real spectra is larger than the synthetic calibration, and depends on the window.**
   - Full-grid c is 1.30–1.72, against the PC2 synthetic median of 1.122 (10–90%: 1.065–1.228).
   - Restricted to E_g ≤ E ≤ 30 eV, c is 1.13–1.21.
   - Two things inflate the full-grid value: high-energy and semicore oscillator strength raise ⟨E²⟩, and the sub-gap Lorentzian tail contributes 0.6–1.3% of ε−1.
   - Since the L2 band upper edge is 2c, this matters directly for the inconclusive H1 (p̂_eff,L = 2.522, CI to 2.644, against an upper edge of 2.556). The integration window for c must be pre-specified before the spectra are analysed.

### 1.3 Cost of plan item 2 (estimates from the index sizes)

- **Download for 300 P_L pairs:** about 0.88 GB (300 × 2.92 MB mean). The smallest 300 pairs total 0.53 GB.
- **Download for 300 P_all pairs:** about 1.0 GB.
- **Disk:** streaming one zip at a time and keeping only the parsed arrays as float32 `.npz`, roughly 50–100 KB per spectrum, keeps peak disk under 50 MB and the final store at about 30–60 MB (estimate).
- **Time:** parsing takes about 1 s per vasprun (measured: 6 files in a few seconds). Wall time is dominated by download; at the polite rate of 1 request per second it is under 15 minutes plus transfer (estimate).
- **No single file exceeds 94 MB** (the largest TBMBJ zip). The cumulative transfer is still above 300 MB, so it needs the user's approval (§5).
- **"Rerun with more empty bands"** cannot be done on the JARVIS data, which have no VASP licence and no WAVECARs. Two partial substitutes:
  - (i) the per-entry f-sum ratio, item 3 above, as a truncation diagnostic;
  - (ii) a band-count test in our own code, §2.4.

---

## 2. Task B: compute stack

### 2.1 Inventory (measured)

- **Present:**
  - Homebrew (`/opt/homebrew`): open-mpi 5.0.11, fftw 3.3.11, openblas 0.3.34, hdf5, gcc/gfortran 16.2.
  - Anaconda (`/opt/anaconda3`, conda 24.11.3, with envs `base`, `fenicsx`, `notagen`). Its base Python 3.12 has numpy 2.5.5 with a matplotlib built for numpy 1.x, which **fails to import**; do not build on it.
  - Homebrew python3.13 and python3.14, and uv 0.12.22.
- **Absent:** mamba, micromamba, and every DFT code (VASP, QE, ABINIT, GPAW, Yambo, SIESTA, CP2K).

### 2.2 Candidates (package metadata and conda dry-runs only, except GPAW)

| Code | osx-arm64 package | Size | TB09 / TB-mBJ | HSE06 | IPA optics, many empty bands | RPA with local fields | DFPT ε∞ | BSE |
|---|---|---|---|---|---|---|---|---|
| **GPAW 26.11.0** | conda-forge `gpaw` nompi osx-arm64 (6.9 MB package). PyPI sdist 2.9 MB. | conda env (isolated pkgs dir, dry-run): 90 packages, **199.4 MB compressed**; installed size not known before install, likely above 300 MB (**estimate**).<br>**Built here instead from source in a uv venv: 220 MB installed**, measured (venv 208 MB + libxc 11 MB). gpaw-data PAW setups: 79.5 MB wheel, 77 MB installed (all elements). | **Yes**: `xc={'name':'TB09'}` (`gpaw/xc/tb09.py`, libxc MGGA_X_TB09, LDA setups). Legacy code path only: the new `gpw` reader cannot reload TB09 files. In non-self-consistent runs, c must be fixed to the SCF value or it silently restarts at c = 1 (found and fixed here, §2.3). | PW-mode hybrids exist. **Optics from hybrid orbitals is not supported** in `gpaw.response` without a nonlocal-commutator term (not verified in docs). Practical route: HSE06 gaps plus `eshift` (scissor). | Yes: `gpaw.response.df.DielectricFunction`, `fixed_density(nbands=…)` | Yes: same object, `ecut` sets the G-vector cutoff | No DFPT; RPA local fields stand in | Yes: `gpaw.response.bse.BSE` (dense diagonalisation) |
| **Quantum ESPRESSO 7.6** | conda-forge `qe` osx-arm64, MPI builds only (openmpi or mpich) | package 241.7 MB; full env (dry-run, isolated) **288.5 MB compressed**, 51 packages. Installed size will exceed 300 MB (**estimate**). | Via libxc (`input_dft='MGGA_X_TB09…'`), **norm-conserving pseudopotentials only**. The QE mailing list reports instability and unreliable non-SCF meta-GGA runs. | Yes (ACE) | `epsilon.x`: IPA, NC only, no local fields | No (needs Yambo) | `ph.x` (LDA/GGA, not meta-GGA) | No (needs Yambo) |
| **ABINIT 10.0.3** | **No osx-arm64 build**: conda-forge has linux-64 and osx-64 (39–41 MB) only; not in Homebrew core | osx-64 under Rosetta, size of env unknown | Via libxc (ixc = −12208, needs `usekden=1`); manual says mGGA usually uses GGA/LDA pseudopotentials | Yes | `optic` utility (IPA) | Yes (GW screening) | Yes (LDA/GGA) | Yes (BSE module) |
| **Yambo 5.3.0** | **No osx-arm64 build** (osx-64 only, 12.5 MB); not in Homebrew | needs QE or ABINIT as well | inherits from ground state | — | Yes | Yes | — | Yes (the reference code) |
| VASP | not available (no licence) | — | Yes (JARVIS's choice) | Yes | Yes | Yes (`LRPA`) | Yes (`LEPSILON`) | Yes |

**Pseudopotential sizes (HTTP HEAD, measured).**
- PseudoDojo NC v0.4 standard: PBE UPF 5.2 MB, LDA (PW) UPF 4.9 MB, PBE psp8 4.7 MB.
- GPAW setups tarball (gpaw-setups-24.11.0): 71.6 MB.

**Choice for the test.** GPAW is the only candidate that:
- runs natively on osx-arm64 under 300 MB;
- has a working TB09;
- covers IPA, local-field RPA and BSE in one code.

### 2.3 GPAW test (measured)

**Setup.**
- Build: libxc 7.0.0 from source (16 s wall) plus GPAW 26.11.0 from source (46 s), no MPI, Homebrew openblas and fftw.
- Structures: fcc primitive cells at the JARVIS OptB88vdW volumes (Si 41.450 Å³, MgO 18.892 Å³), scaled by ±2% in lattice parameter (hydrostatic, ≈ ±6% in volume).
- Cut-offs: PW 500 eV (Si) and 600 eV (MgO).
- SCF: TB09 with self-consistent c on a Γ-centred 8³ mesh.
- Non-SCF: fixed density on N³ meshes with c frozen.
- Optics: IPA (`ecut` 5 eV, G = 0 only), 36 bands as in JARVIS, η = 0.1 eV, `intraband=False`.

**Pitfalls found.**
- MgO TB09 did not converge with GPAW's test mixer (0.8, 10, 50) in more than 110 iterations. It converged with Mixer(0.1, 5, 50) in 50 iterations at 0% strain, and in 97 (−2%) and 90 (+2%).
- Without freezing c, the non-SCF Si gap dropped from 1.305 to 0.908 eV, with ε 12.88 instead of 10.75.

**k-point convergence, TB09 IPA ε∞ (measured).** Wall times are per single-core process. "nscf" is the non-SCF run that produces the bands; "df" is the dielectric-function step.

| | N = 6 | 8 | 11 | 12 | 16 | 20 |
|---|---|---|---|---|---|---|
| Si TB09 0% | — | 10.747 (24 s + 2 s) | — | 10.339 (58 s + 4 s) | **10.308** (132 s + 16 s) | 10.305 (357 s + 24 s) |
| Si TB09 −2% | — | 10.757 | — | 10.347 | 10.315 (145 s + 8 s) | 10.312 (221 s + 17 s) |
| Si TB09 +2% | — | 10.877 | — | 10.447 | 10.411 (193 s + 14 s) | 10.407 (289 s + 20 s) |
| Si PBE 0% | — | 14.695 | 13.750 | 13.652 | 13.522 (192 s + 13 s) | — |
| MgO TB09 0% | 2.534 (15 s + 2 s) | **2.531** (23 s + 5 s) | — | 2.531 | 2.531 (125 s + 16 s) | — |
| MgO TB09 −2% | 2.516 | 2.512 (22 s + 4 s) | — | 2.512 | 2.512 | — |
| MgO TB09 +2% | 2.557 | 2.553 (24 s + 4 s) | — | 2.553 | 2.553 | — |
| MgO PBE 0% | 3.236 | 3.216 | — | 3.214 | 3.213 | — |

- **Convergence to 0.02 in ε∞:**
  - **Si needs N ≥ 16.** N = 12 is still 0.03–0.04 high and N = 8 is 0.44 high.
  - **MgO needs N ≥ 8.** At 8 it is within 0.001 of 16.
- **SCF (TB09, 8³ mesh) wall time:**
  - Si: 15–22 s (24–35 iterations) on an idle machine, up to 137 s with ten jobs running and the RAM full.
  - MgO: 29–51 s (50–97 iterations), up to 88 s under load.
- **Total per converged strain point (SCF + non-SCF + IPA):** about 3–4 single-core minutes for Si and 1–1.5 for MgO (**measured**). Peak RSS was 0.15–0.5 GB per job.

**Gaps and comparison with JARVIS (same structures, 0%).** Gaps are taken on the k-mesh, as JARVIS's are.

| | GPAW TB09 gap | JARVIS TB-mBJ gap | GPAW TB09 ε∞ (converged) | JARVIS TB-mBJ ε (11³ / 8³ mesh) | TB09 c: GPAW / VASP | GPAW PBE ε∞ | JARVIS OptB88vdW ε |
|---|---|---|---|---|---|---|---|
| Si | 1.275 (N = 20) | 1.277 | 10.305 | 10.741 (−4.1%) | 1.135 / 1.061 | 13.52 (N = 16); 13.75 at N = 11 | 13.486 (11³) |
| MgO | 6.712 | 6.805 | 2.531 | 2.541 (−0.4%) | 1.432 / — | 3.213 | 3.100 (OptB88vdW gap 5.13, PBE 4.65) |

- In GPAW, Si ε∞ at the 11³ mesh JARVIS used is 1.7% above the converged value for PBE. The JARVIS Si OptB88vdW value is therefore probably not k-converged at the 0.02 level (**inference from a different code**).
- The JARVIS meshes were converged on total energy, not on ε.
- PBE→TB09 in GPAW gives y = 0.297 (Si) and 0.369 (MgO), against JARVIS OptB88vdW→TB-mBJ 0.248 and 0.310. GPAW's semilocal reference is PBE, not OptB88vdW. Cross-code agreement on TB09 ε∞ is 0.4–4%, which is the same order as the effects in the paper. **Codes must not be mixed** within any slope.
- **Spectra from GPAW** (IPA, 36 bands):
  - ε₁(0) equals the KK value of its own ε₂ to 0.001.
  - f-sum TB09/PBE = 0.999 (Si) and 1.001 (MgO). The VASP check gave the same.
  - Full-grid c is 1.328 (Si TB09) and 1.566 (MgO TB09), against VASP's 1.354 and 1.579. The same diagnostics can therefore be computed from our own runs.

**Strain response (TB09, converged meshes; measured).**

| | −2% (gap, ε∞) | 0% | +2% | d ln(ε−1)/d ln E_g (−2→+2%) | same, after removing the ω_p² ∝ 1/V density change (−2 d ln E_P/d ln E_g) |
|---|---|---|---|---|---|
| Si (N = 20) | 1.166, 10.312 | 1.275, 10.305 | 1.368, 10.407 | **+0.06** | +0.82 |
| MgO (N = 16) | 7.323, 2.512 | 6.712, 2.531 | 6.153, 2.553 | **−0.15** | −0.84 |

Two design problems for plan item 1 appear immediately. Both rest on two crystals and are illustrative only.

1. **Strain changes the electron density as well as the gap.** Under hydrostatic strain, ħω_p² ∝ 1/V moves with the gap, so the raw within-material slope is far from both the OPT→MBJ slope (−0.57) and the Moss slope (−0.93). After the density change is removed, as the Penn decomposition does, the MgO slope is −0.84.
2. **The band-edge gap can move against the optical gap.** In Si the indirect gap *opens* on expansion while the direct E₁/E₂ transitions that dominate ε move down, so ε and E_g rise together. A strain series therefore needs the response defined against the Penn gap or a direct-gap or spectral mean, not only the fundamental gap. Biaxial strain adds crystal-field splitting on top.

### 2.4 Benchmarks of plan items 2 and 3 in GPAW (measured)

- **Band truncation, 36→72 bands:**
  - Si (N = 12): 10.3394 → 10.3409 (+0.015%). Wall time went from 62 s to 224 s.
  - MgO (N = 8): 2.5312 → 2.5385 (+0.29%). Wall time went from 28 s to 65 s.
  - For 2-atom cells, 36 bands is already converged to ≤ 0.3%. The truncation question is for large cells, where JARVIS used 3×.
- **RPA with local fields** (Hartree kernel, `ecut` = 50 eV; convergence in `ecut` not tested):
  - Si (N = 12): 10.339 → **9.521 (−7.9%)**, df step 8 s.
  - MgO (N = 8): 2.531 → **2.369 (−6.4%)**, df step 6 s.
  - For 2-atom cells the local-field step costs seconds on top of the non-SCF run.
- **BSE (Si, TB09, 8³ mesh without symmetry, 4 valence and 4 conduction bands, `ecut` 50 eV):** measured on one core.
  - Ground state plus 512-k non-SCF (40 bands): 419 s.
  - BSE code in RPA mode (8,192 pair orbitals, dense diagonalisation): 261 s, ε(0) = 10.11. This is not a converged value: only 4 conduction bands and 8³ k-points were used.
  - BSE mode: the screened-interaction step took 12 s per q-point for 512 q-points. GPAW's own projection was **1 h 46 min** for that step alone. The run was stopped after about 11 min. Peak RSS was about 0.5 GB.
  - With symmetry on, the screened-interaction step would cover 29 irreducible q-points instead of 512 (estimate: roughly 6 min).
  - A converged static BSE ε∞ needs at least 12³–16³ k-points and more bands. That is 10⁵ or more pair orbitals, beyond dense diagonalisation in 16 GB. The standard route is BSE minus RPA in a small band window, added to the converged RPA value, or an iterative (Haydock) solver on HPC.

---

## 3. Task C: cost model

### 3.1 Basis

- **Measured:** 1–4 single-core minutes per converged TB09 strain point for a 2-atom cell (SCF + non-SCF + IPA ε). That is about 1–1.5 min for wide-gap insulators (MgO, k = 8³) and 3–4 min for semiconductors (Si, k = 16³).
- **Scaling to larger cells (estimate):** at fixed k-point density, plane-wave cost grows roughly as (N_at/2)² to (N_at/2)³.
- **Candidate pool:** P_L has 410 entries (227 formulas) with N_at ≤ 8, and 585 with N_at ≤ 12, so 50–100 crystals of ≤ 8 atoms are available. For ≤ 8 atoms the factor is 4–64 (estimate).
- **Biaxial strain** lowers the symmetry and enlarges the irreducible wedge by about 2–4 times (estimate).
- **TB09 SCF failures:** MgO needed a non-default mixer; budget 1.5 times for reruns (estimate).
- **"HPC" means** one 128-core node at 1 core-hour per core per hour, 4 GB per core.

### 3.2 Per plan item

| Plan item | Work | This Mac (10 cores, about 8 single-core jobs at once, 16 GB shared with the desktop) | HPC (core-hours) | Verdict |
|---|---|---|---|---|
| **1a. Strain series at TB09** | 100 crystals × 9 states (0%, ±1, ±2% hydrostatic, ±1, ±2% biaxial) = 900 calculations, plus 100 PBE references at 0% | **Estimate:** 6–60 core-min per calculation, median about 15, so roughly 150–900 core-h including the biaxial and rerun factors. Wall time 1–5 days. Memory limits concurrency for 8-atom cells (1–3 GB per job, estimate). | 150–900 core-h, about 1–7 node-hours | **Local-feasible for 50 crystals with ≤ 6 atoms; HPC preferable for 100 crystals.** |
| 1b. Cross-material slope at the same level | Comes free from the 0% points (n = 50–100). For a stable β_B, add 300–500 more 0% TB09 + PBE calculations | **Estimate:** 50–500 core-h, 1–3 days | 50–500 core-h | Local-feasible, HPC preferable |
| 1c. HSE06 subset | 20 crystals × 5 strains | **Not measured.** Hybrid PW SCF is typically 10–100 times semilocal for small cells (estimate). GPAW optics from hybrid orbitals are not supported; only a scissor (`eshift`) is possible (unverified). | about 10³–10⁴ core-h (order-of-magnitude estimate); VASP or QE+Yambo on HPC | **HPC-needed.** Impractical locally |
| **2a. JARVIS spectra (both levels), f-sum, c, split** | 300 entries; download, parse, integrate | **Measured** per entry: under 1 MB download per level for small cells, parsing in seconds. In all, about 0.9–1.0 GB transfer (estimate from the index), under 1 h, under 100 MB kept. | — | **Local-feasible** (needs approval for the 0.9–1.0 GB cumulative download) |
| 2b. "More empty bands" reruns | Not possible for the JARVIS VASP runs themselves. Our substitute: per-entry f-sum saturation, plus GPAW 36→72-band tests on a handful of crystals | **Measured:** doubling the bands costs 2.3–3.6 times the base calculation, and the changes were +0.015% (Si) and +0.29% (MgO). For 10 larger cells (8–20 atoms), estimate 5–50 core-h. | — | Local-feasible (as a GPAW-internal test only) |
| **3a. RPA with local fields** | 10–20 crystals | **Measured:** +6–8 s on top of the non-SCF run for 2-atom cells (`ecut` 50 eV); local fields lowered ε by 6–8%. Estimate including `ecut` convergence (50→150 eV): 1–20 core-h in all. | — | **Local-feasible** |
| 3b. DFPT ε∞ | 10–20 crystals | No DFPT in GPAW. QE (ph.x) needs an install above 300 MB; ABINIT has no osx-arm64 build. GPAW can add an ALDA kernel to the local fields (`xc='ALDA'`, untested here) as a proxy. | QE ph.x: about 1–10 core-h per small cell (estimate) | HPC or user-approved install |
| **3c. BSE** | a few small cells | **Measured** (Si, toy settings): 261 s for the dense-diagonalisation step; a GPAW-projected 1 h 46 min for the screened interaction without symmetry. **Estimate** for a converged ε∞: 50–500 core-h per 2-atom cell, with a memory need above 16 GB. | 10³–10⁴ core-h for 10–20 crystals (estimate) | **HPC-needed.** Locally only for toy windows or the BSE–RPA correction in small cells |
| **4. Experimental expansion** | curation of Shannon 2017 + 2002, refractiveindex.info, Petousis, Nakano | No computation; 1–3 days of curation (estimate) | — | Local-feasible |

### 3.3 What is lost by not using VASP

- **Absolute values differ by up to about 4%** (Si TB09 ε∞: GPAW 10.31 against JARVIS 10.74; MgO 2.53 against 2.54). The TB09 c parameter also differs (Si: 1.135 against 1.061). Causes include the PAW datasets, the frozen-core treatment and k-sampling.
  - GPAW results therefore **cannot be paired with JARVIS values**.
  - Every slope in the revision must be computed entirely within one code: β_W from strain, β_W from PBE→TB09 on the same crystals, and β_B from the same calculations at 0%.
- **The semilocal level is PBE, not OptB88vdW.** GPAW has vdW-DF-family functionals, but whether optB88-vdW is available was not checked. OptB88vdW and PBE gaps differ (MgO: 5.13 against 4.65 eV).
  - Use the JARVIS OptB88vdW-relaxed structures unchanged (as done here).
  - Recompute the XC contrast as PBE→TB09 in GPAW.
  - Recompute β_B in GPAW TB09 over the same 50–100 crystals plus, ideally, 300–500 more at 0%.
  - Report the code shift by re-estimating the paper's β_W and β_B on that same subset from JARVIS (β_W, β_B, δ in JARVIS against in GPAW).
  - The paper's δ = β_W − β_B is a within-dataset contrast, so what has to transfer is the contrast, not the absolute ε.
- **Within-code consistency is preserved**:
  - same PAW setups, cut-off and k-density for all strain states;
  - c either self-consistent per state (as here) or frozen at the 0% value. Choosing between these two is a design decision: a self-consistent c changes the potential with strain.

---

## 4. Task D: experimental ε∞ / long-wavelength n

These sources were found by a delegated literature search. The DOIs were re-checked on Crossref in this session, and so was the size of the Shannon 2017 deposit (750,940 bytes). Counts are from the sources; "matchable" counts are **estimates**.

| Source | DOI / URL | N | Quantity | Machine-readable | Licence / reuse | JARVIS-matchable (estimate) |
|---|---|---|---|---|---|---|
| **Shannon, Lafuente, Shannon, Downs, Fischer (2017)**, "Refractive indices of minerals and synthetic compounds", Am. Mineral. 102, 1906 | 10.2138/am-2017-6144; deposit `http://www.minsocam.org/MSA/AmMin/TOC/2017/Sep2017_data/AM-17-96144.zip` (0.75 MB) | 2,946 entries (1,933 minerals, 1,019 synthetic) | n_x, n_y, n_z and mean n_D (589.3 nm); measured and ideal formula; no space group | **xlsx** (663 kB) | MSA deposit page: "pure datasets are not copyrightable"; cite | 250–400 (about 540 anhydrous ideal-stoichiometry formulas) |
| **Shannon, Shannon, Medenbach, Fischer (2002)**, "Refractive index and dispersion of fluorides and oxides", J. Phys. Chem. Ref. Data 31, 931 | 10.1063/1.1497384 | 509 oxides + 55 fluorides | **n∞ and n_D** from one-term Sellmeier fits (E₀, E_d) | PDF tables only; not open access | AIP/JPCRD copyright on the tables; numbers are facts | 250–350; large overlap with 2017. Gives n∞ directly and calibrates n_D→n∞ |
| Shannon & Fischer (2016), Am. Mineral. 101, 2288 | 10.2138/am-2016-5730; deposit AM-16-105730 (0.79 MB) | about 630 minerals in Table A1 | polarizabilities, observed and calculated n_D | xlsx | as above | mostly a subset of 2017 |
| Nezamabadi et al. (2025), Eur. J. Mineral. 37, 889 (iodides, bromides) | 10.5194/ejm-37-889-2025 | 42 | n_D | xlsx | CC BY 4.0 | 15–30 |
| refractiveindex.info, full main shelf (current source) | 10.1038/s41597-023-02898-2; GitHub repository | about 190 non-metallic solids on the main shelf | n(λ) | YAML | CC0 | 120–150 in all, so +70–100 over the current 49 |
| Petousis et al. (2016), PRB 93, 115151 | 10.1103/PhysRevB.93.115151 | 85 with n | n near 590 nm, MP IDs | APS supplement (format unverified) | APS | 70–85 |
| Nakano & Sakai (2018), J. Appl. Phys. 123, 015104 (TB-mBJ optics of 70 semiconductors) | 10.1063/1.5006170 | 70 | experimental n, k (from Palik) | paper tables (unverified) | AIP | about 60; covers semiconductors that Shannon lacks |
| Zhao & Cole (2022), Sci. Data 9, 192 (text-mined) | 10.1038/s41597-022-01295-5; figshare 10.6084/m9.figshare.12781142 | 49,076 records | n, ε (wavelength often missing) | CSV 27.6 MB (above the 20 MB limit, **not downloaded**) | CC BY 4.0 | low confidence; films, glasses and organics mixed in |
| Li, JPCRD 5, 329 (1976); 9, 161 (1980) (alkali and alkaline-earth halides) | 10.1063/1.555536; 10.1063/1.555616 | — | evaluated dispersion formulas | PDF (NIST reprints 10–12 MB) | JPCRD | 20–30 high-quality anchors |
| Madelung, *Semiconductors: Data Handbook* / Landolt–Börnstein III/41 | 10.1007/978-3-642-18865-7 | — | ε(∞), ε(0) | book / SpringerMaterials (subscription) | Springer | 100+ (unverified); manual transcription |
| Palik; CRC Handbook; Dmitriev et al. | — | — | n(λ), n_D, Sellmeier | print / subscription | publisher copyright | overlap with the above |

**Caveats.**
- The Shannon tables are dominated by oxides and fluorides, and exclude lone-pair and uranyl compounds.
- n_D (589 nm) must be converted to n∞, either with Shannon's 2002 dispersion constants or with a single-oscillator correction. This conversion adds a systematic error for small-gap crystals.
- Polymorph matching needs mineral name → space group (RRUFF/Mindat/ICSD) and then the JARVIS `spg_number`.
- Realistic expansion is from 49 to about 300–500 matched crystals (**estimate**).

---

## 5. Decisions for the user

1. **Download of JARVIS spectra (plan item 2).** About 0.9 GB for 300 P_L entries, or 1.0 GB for 300 P_all entries. These are per-entry zips of 0.3–94 MB each, MD5-checked; each is streamed and deleted after parsing, keeping under 100 MB. The cumulative total is above the 300 MB rule, so it needs a yes. Coverage is 75% of P_L and 77% of P_all; the remaining 25% have no raw zip, and the XML-page route is unverified.
2. **Keep or delete the GPAW test env** (220 MB, below the limit, currently kept; §6). A full study would add about 0.5–2 GB of working files (`.gpw` files written with mode='all' for large cells; estimate). They can be deleted per calculation, as in the test.
3. **Larger installs, only if wanted.**
   - QE 7.6 (conda-forge osx-arm64, MPI): 288.5 MB compressed, more than 300 MB installed (estimate). Needed only for DFPT ε∞ (ph.x) or as a Yambo front end.
   - The conda-forge GPAW env: 199.4 MB compressed, installed size unknown. Not needed, because the source build works.
   - ABINIT and Yambo have no osx-arm64 packages.
4. **HPC access.** Needed for HSE06 and BSE beyond toy settings, and advisable for a 100-crystal strain series:
   - plan items 1 and 1b: 200–1,400 core-h (estimate);
   - plan item 1c: 10³–10⁴ core-h.
   - A VASP licence on HPC would remove the code-mismatch problem altogether, because the JARVIS INCARs are in the raw zips.
5. **Design decisions before any calculation** (pre-specify them in a v2 amendment):
   - the response variable for strain: the fundamental gap, the direct gap, or the Penn gap, and whether ω_p is removed;
   - c frozen or self-consistent under strain;
   - the c integration window;
   - the hydrostatic and biaxial set;
   - the per-entry f-sum reference (the PAW NELECT).

## 6. Clean-up and disk

- **Deleted:**
  - all JARVIS downloads: the raw-files index (6 MB zip, 37 MB JSON), the 6 entry zips and the extracted files (3.7 MB zipped, about 41 MB unzipped), and the Si XML page;
  - the GPAW and libxc sources and build trees (about 105 MB in total);
  - the uv cache (256 MB, clone-shared);
  - temporary GPAW `.gpw` files;
  - the build-only tools (cmake, ninja);
  - **530 MB of conda-forge repodata** that the `conda --dry-run` calls had written into `/opt/anaconda3/pkgs/cache`. These were 2 JSON and 2 `.solv` files plus their `.info.json`, timestamped 2026-11-30 23:56 and verified to come from the conda-forge `osx-arm64` and `noarch` channels. The cache is back to 62 MB.
- `scripts/fetch_data.sh` was **not** run, so the project `data/` directory is unchanged at 92 KB.
- **Kept, under the 300 MB limit:**
  - the GPAW test env, **220 MB**, at `<scratch> `venv` 208 MB (numpy, scipy, ase, gpaw, gpaw-data, setuptools, pybind11) and `libxc` 11 MB. It runs with `source …/gpaw_env/venv/bin/activate`.
  - the test logs and spectra (2.8 MB) in `…/scratchpad/gpaw_runs/`, and the scripts (40 KB) in `…/scratchpad/scripts/`.
  - To remove them: `rm -rf` on those three folders.
- Net new disk use from this task, besides this report: **about 223 MB**, all in the session scratchpad.

## 7. Sources

- jarvis-tools `jarvis/db/figshare.py` (master): https://github.com/usnistgov/jarvis/blob/master/jarvis/db/figshare.py
- figshare raw-files article: https://api.figshare.com/v2/articles/13154159 (doi:10.6084/m9.figshare.13154159)
- Raw-files index: https://ndownloader.figshare.com/files/25295732
- figshare API rate limiting: https://docs.figshare.com/ (section "Rate limiting")
- JARVIS per-entry XML: https://www.ctcms.nist.gov/~knc6/static/JARVIS-DFT/JVASP-1002.xml
- Choudhary et al., Sci. Data 5, 180082 (2018), doi:10.1038/sdata.2018.82 (JARVIS optics settings; see `paperorchestra/output/05_refine/methods_checks.md`)
- GPAW 26.11.0 source (PyPI sdist) `gpaw/xc/tb09.py`, `gpaw/response/df.py`, `gpaw/response/bse.py`: https://pypi.org/project/gpaw/26.11.0/ ; gpaw-data 1.2.1: https://pypi.org/project/gpaw-data/
- libxc 7.0.0: https://gitlab.com/libxc/libxc/-/archive/7.0.0/libxc-7.0.0.tar.bz2
- conda-forge package metadata: https://api.anaconda.org/package/conda-forge/{gpaw,qe,abinit,yambo,libxc,gpaw-data}
- QE TB09 via libxc: Germaneau, Su, Zheng, Comput. Phys. Commun. (implementation), and QE users list threads https://lists.quantum-espresso.org/pipermail/users/2014-October/030917.html , https://lists.quantum-espresso.org/pipermail/users/2015-April/031989.html
- ABINIT `ixc` documentation: https://docs.abinit.org/variables/basic/#ixc
- PseudoDojo tables: https://www.pseudo-dojo.org/pseudos/nc-sr-04_pbe_standard_upf.tgz (and `_pw_`, `_psp8` variants)
- Experimental sources: the DOIs in §4 (Crossref-checked: https://api.crossref.org/works/<DOI>)

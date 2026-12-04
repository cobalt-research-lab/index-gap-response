# LOG — A-39 empirical within-material slope (pressure, temperature)

Every number below is copied from the file given in square brackets. Paths are relative to `commsmat-research/`. Abbreviations: **E** = `results/revision/empirical`; **R** = `E/results.json`. Numbers are rounded to 3 decimals; full precision is in the files. "CI" = 95 % percentile interval from 4,000 bootstrap resamples over crystals, `numpy.default_rng(20261204)`. This is a **new, post-review, non-confirmatory** analysis on a small convenience sample. Executed 2026-12-04 by an AI agent under a shortened time box (collection closed early by the coordinator); **no human scientific review**.

## A. Plan and timing
- Plan: `research/AMENDMENT_A39_empirical_within.md`, frozen **2026-12-04T15:49:22Z**, SHA-256 `c313edd2437f1784dc7efc76a82e1c5dcffc0a6a7f62c68510f1056c3f6770e1` [research/FREEZE_HASHES_A39.txt]. Written before any value was extracted. The hash was re-checked after the analysis and is unchanged.
- Data collection: 2026-12-04 about 15:50Z to 16:48Z. Six collection agents searched open sources and wrote one row per value, each with a verbatim quote and its location. Raw files: `E/data/raw_p_semis.csv` (42 rows), `raw_p_insul.csv` (95), `raw_p_gaps_B.csv` (120), `raw_temperature.csv` (229), `raw_r2_insul_gaps.csv` (22), `raw_r2_semis_dn.csv` (48).
- Curation: the lead agent chose one row set per crystal, using the plan's tier rules: `E/data/pressure_crystals.csv`, `E/data/temperature_crystals.csv` and `E/data/pressure_sensitivity_rows.csv`. Sources are summarised in `E/data/sources.csv`.
- Analysis: `scripts/empirical/analyse.py`, which writes R, `E/per_crystal_pressure.csv`, `E/per_crystal_temperature.csv` and `E/figures/figE1_within_slopes.png`, `figE2_slope_comparison.png`.

**Implementation notes made after the freeze.** None of them changes an estimand.
1. Three algebraically equivalent routes give a_ε = d ln(ε∞−1)/dP:
   - from dn/dP: 2n(dn/dP)/(n²−1), as written in the plan (used for diamond);
   - from the measured r = d ln ε∞/d ln V: −r·ε/((ε−1)B) (GaAs, Ge, ZnO, GaN, AlN; Goñi's ε∞ is extrapolated to zero photon energy, which is the plan's preferred long-wavelength limit);
   - from piezo-optic constants: dn/dP = (n³/2)(q11+2q12) (ZnSe), and for Si r = (q11+2q12)/(3ε).
   The r route makes the raw estimate depend on B as well.
2. Where several bulk moduli existed, the median of same-tier values was taken, as the plan specifies.
3. Rows whose wavelength or n was not stated were excluded (InP, 3C-SiC, c-BN, KI); the plan did not cover this case.
4. No row met tier A for pressure; every pressure crystal is tier B. For temperature, only ZnSe is tier A.
5. The lead agent did **not** re-read each primary document. Crossref metadata was checked for 9 key DOIs: 8 matched and 1 failed (`E/data/sources.csv`). The values rest on the collection agents' verbatim quotes in the raw CSVs.

## B. Crystals with usable data
**Pressure: N = 8.** GaAs, Ge, Si, ZnO, GaN, AlN, diamond, ZnSe [E/per_crystal_pressure.csv].
- Diamond is excluded from the ratio median because |a_g| = 0.0009 GPa⁻¹ is below 0.002 (small-denominator rule), so N_ratio = 7.
- Si and Ge enter with their indirect fundamental gap, and Si's gap closes under pressure (a_g < 0).

Excluded:
- No measured gap pressure coefficient found in open sources: LiF, NaCl, KCl, KBr, CaF₂, SrF₂, BaF₂, MgF₂, MgO, CaO, Al₂O₃, α-SiO₂ and rutile, although these have measured dn/dP. For NaCl and KBr, only the sign of the exciton shift was found [raw_r2_insul_gaps.csv].
- Measured above 0.8 E_g, which the frozen rule excludes: CdS (589 nm vs 2.41 eV) and GaP (632.8 nm vs 2.26 eV).
- Gap coefficient available only for a different phase: wurtzite ZnS.
- No pressure derivative of n or ε: InAs, GaSb, CdTe, ZnTe.
- Wavelength not stated: InP, 3C-SiC, c-BN, KI.

**Temperature: N = 8 raw, 7 density-corrected.** Si, Ge, GaAs, InP, CdTe, ZnSe, ZnS, GaN; InP has no α and is in the raw set only [E/per_crystal_temperature.csv].
- Excluded for lack of dE_g/dT: the halides and oxides, which do have dn/dT.
- Excluded for lack of optical dn/dT: diamond and GaP.

## C. Per-crystal pressure results [E/per_crystal_pressure.csv]
| Crystal | ε∞ | B (GPa) | a_ε (GPa⁻¹) | a_ε − 1/B | a_g = d ln E_g/dP | β_P raw | β_P corrected |
|---|---|---|---|---|---|---|---|
| GaAs | 10.92 | 75.3 | −0.0107 | −0.0240 | 0.0869 | −0.123 | −0.276 |
| Ge (indirect L) | 15.94 | 73.15 | −0.0231 | −0.0367 | 0.0772 | −0.299 | −0.476 |
| Si (indirect X) | 11.77 | 98.0 | −0.0026 | −0.0128 | −0.0127 | +0.203 | +1.007 |
| ZnO | 3.694 | 153.5 | −0.0044 | −0.0109 | 0.0073 | −0.599 | −1.489 |
| GaN | 5.009 | 223.5 | −0.0068 | −0.0113 | 0.0122 | −0.558 | −0.925 |
| AlN | 4.535 | 210.0 | −0.0020 | −0.0067 | 0.0081 | −0.241 | −0.828 |
| diamond | 5.847 | 442.0 | −0.0012 | −0.0034 | 0.0009 | (−1.255) | (−3.730) |
| ZnSe | 5.774 | 64.0 | −0.0031 | −0.0187 | 0.0273 | −0.112 | −0.684 |

Diamond's ratios are shown in parentheses because it fails the small-denominator rule.

## D. Pooled estimates [R]
| Estimand | N | Through-origin β (CI) | Median ratio (CI), N_ratio | Leave-one-out range |
|---|---|---|---|---|
| **β_P raw** | 8 | **−0.197 (−0.303 to −0.107)** | −0.241 (−0.558 to −0.112), 7 | −0.275 to −0.127 |
| **β_P corrected** (primary) | 8 | **−0.377 (−0.641 to −0.242)** | −0.684 (−0.925 to −0.276), 7 | −0.485 to −0.310 |
| β_T raw | 8 | −0.352 (−0.420 to −0.266) | −0.368 (−0.457 to −0.228), 8 | −0.367 to −0.331 |
| β_T corrected | 7 | −0.379 (−0.422 to −0.317) | −0.408 (−0.512 to −0.309), 7 | −0.392 to −0.352 |

The through-origin estimate weights crystals by a_g², so it is driven by the small-gap crystals GaAs and Ge. The median ratio weights all crystals equally and is more negative.

**Pressure sensitivity analyses** [R → `pressure_sensitivity`]

| Set | N | Corrected, through-origin (CI) | Median (CI) |
|---|---|---|---|
| Direct-gap crystals only (drop Si, Ge, diamond) | 5 | −0.334 (−1.048 to −0.283) | −0.828 (−1.489 to −0.276) |
| S_dir (Ge with its direct E0 coefficient, 0.121 eV/GPa at E0 = 0.801 eV; Si and diamond dropped) | 6 | −0.268 (−0.821 to −0.248) | −0.756 (−1.207 to −0.259) |
| Si from the Cardona 1959 coefficient | 8 | −0.374 (−0.601 to −0.228) | — |
| Without ZnSe | 7 | −0.361 (−0.523 to −0.007) | −0.652 (−1.207 to 0.366) |

Raw versions of the same sets: direct-gap only −0.133 (−0.520 to −0.122); S_dir −0.147 (−0.276 to −0.124).

**Penn-gap channel** [R → `pressure_per_crystal_Penn_gap`]
- The quantity is −a_corr/2 = d ln E_P/dP.
- Its ratio to d ln E_g/dP is 0.14 (GaAs), 0.24 (Ge), 0.34 (ZnSe), 0.41 (AlN), 0.46 (GaN) and 0.75 (ZnO).
- So under pressure the mean (Penn) gap moves by a fraction of the band-edge shift.

## E. Comparison with the cross-material slopes [R; reference values from results/revision/experiment/LOG.md and results/key_numbers.json]

| Slope | Value (CI) |
|---|---|
| β_exp (cross-material, Matbench gaps, n = 24) | −1.162 (−1.577 to −0.800) |
| β_MBJ | −1.027 (−1.220 to −0.770) |
| β_B (P_all, MBJ) | −0.926 (−0.949 to −0.901) |
| β_W (level swap) | −0.569 (−0.593 to −0.546) |
| **β_P corrected (this study)** | **−0.377 (−0.641 to −0.242)** |
| β_P raw (this study) | −0.197 (−0.303 to −0.107) |
| β_T corrected (this study) | −0.379 (−0.422 to −0.317) |

Differences (approximate normal CI, plan §4):
- β_P,corr − β_exp = +0.785 (+0.348 to +1.221).
- β_P,corr − β_B = +0.549 (+0.348 to +0.750).
- β_T,corr − β_exp = +0.783 (+0.391 to +1.175).

## F. Decision (frozen rules, plan §5)
- **Primary β_P,corr:** N = 8 ≥ 5 and L = −0.641 > −0.800, so the plan's **"within-material coupling is weaker than cross-material (experimental)"** wording is allowed. It is also weaker than β_B (L > −0.901). β_W = −0.569 lies inside the CI, so the result is consistent with the level swap.
- **Raw β_P:** also weaker than β_exp. β_W lies outside its CI: the raw slope is weaker still, because density raises ε.
- **β_T (context only, plan §5):** also weaker, both raw and corrected.

Robustness caveat, stated plainly:
- The strict criterion (L > −0.800) **fails** in two of the four pressure sensitivity sets: direct-gap only (L = −1.048) and S_dir (L = −0.821).
- It also fails for the primary corrected median ratio, whose CI lower bound is −0.925. In the no-ZnSe set the median CI is −1.207 to 0.366 and the through-origin CI is −0.523 to −0.007, which almost reaches zero.
- Every point estimate (through-origin and median, raw and corrected, pressure and temperature) is less negative than β_exp = −1.162. The firm part of the claim is therefore the direction. Its size (a within slope of about −0.3 to −0.7) depends on how crystals are weighted.

## G. Limitations
- Small convenience sample: 8 tetrahedral semiconductors and wide-gap nitrides/oxides for pressure, and no ionic crystals. Every pressure row is tier B: at least one quantity per crystal comes from a handbook (Ioffe), a compilation, a secondary quotation or a micro-rod or exciton proxy.
- **Indirect gaps.** For Si the fundamental gap closes under pressure while ε falls, which gives a positive ratio. The fundamental gap is not the gap that controls ε under pressure, as the Penn-channel ratios in §D show.
- **Different conditions.** The gap and ε coefficients come from different samples and temperatures: GaN and ZnO gaps from epilayers or micro-rods, ZnSe from a bound exciton at low T, diamond from a secondary source.
- **Temperature confounders** are not removed: electron–phonon renormalisation dominates dE_g/dT. Several temperature inputs are vendor data (GaAs and CdTe from Crystran) or secondary (InP, GaN).
- **Not checked:** DOIs other than the 9 in `sources.csv`. One DOI failed (Si gap, Solid State Commun. 17, 1021), so that citation rests on journal, volume and page.
- No raw PDFs were kept and no file exceeded 20 MB.

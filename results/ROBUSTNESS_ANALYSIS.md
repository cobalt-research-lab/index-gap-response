# Robustness and sensitivity (spec §23)

Source: `results/tables/sensitivity_S1_S13.csv`, `results/tables/heterogeneity_S12.csv`, exploratory tables in `results/tables/exploratory_*.csv`. Estimates are p̂ in P_L unless stated (primary 2.522, 95 % CI 2.411–2.644; calibrated L2 band [2.030, 2.556]).

| Test | Assumption probed | Why it matters | Expected if the assumption fails | Observed | Effect on conclusion |
|---|---|---|---|---|---|
| S1 per tensor component (n = 2,583) | isotropic average adequate | anisotropic crystals | different slope | 2.520 (2.407–2.640) | none |
| S2 "3D-bulk" label only (n = 244) | JARVIS "intercalated ion" entries behave like bulk | 72 % of P_L carry that label | shift | **3.031 (2.864–3.170)**, above L2, at L3's lower edge | **large**: p_eff depends on the subset; H1 not robust |
| S3 + 2D-bulk (n = 933) | dimensionality filter | layered crystals | shift | 2.550 (2.432–2.666) | none |
| S4 ICSD-tagged (n = 484) | hypothetical structures distort | many JARVIS entries are predicted | shift | 2.457 (2.300–2.615) | small; CI overlaps L2 edge |
| S5 one per formula (n = 463) | duplicates inflate | 342 formula+spg duplicates in P_all | shift/narrower CI | 2.517 (2.398–2.640) | none |
| S6 Δ ≥ 0.2 / 0.5 eV; E_g,O ≥ 0.5 / 1.0 eV | small-Δ and narrow-gap entries | noise, metallic tails | shift | 2.522 / 2.516 / 2.504 / 2.482 | none |
| S7 local fields (n = 333) | IPA omission cancels in y | local fields reduce ε | shift | 2.416 / 2.455 / 2.443 (see VALIDATION_RESULTS) | none at this precision |
| S8 Theil–Sen / Huber | outliers drive OLS | implausible MBJ gaps | shift | 2.702 (2.576–2.835) / 2.541 (2.435–2.644) | Theil–Sen above L2: the median ratio y/u is inflated by the offset at small u |
| S9 drop K, Ca (n = 586) | 3p semicore excluded from valence count | K/Ca miscount biases E_P | shift | **2.843 (2.715–2.965)** above L2 | **moderate**: valence convention matters even in P_L |
| S10 ε̄ ≤ 20 (n = 856) | high-ε entries dominate | leverage | shift | 2.519 (2.402–2.638) | none |
| S11 leave one family out | one family drives the result | oxides dominate | shift | 2.449–2.606 | none for the pooled estimate |
| S12 heterogeneity (descriptive) | single universal exponent | κ edge-localisation predicts lower p at small E_g/E_P | p rising with E_g/E_P | p **falls** from 2.936 (Q1) to 2.045 (Q5); Q5 − Q1 = −0.891 (−1.229 to −0.602) | edge-localisation signature **not** seen; pattern is what a constant offset in y would produce (exploratory reading) |
| S13 with intercept | Eq. (1) passes through the origin | non-gap MBJ effects | intercept ≠ 0 | intercept 0.088 (0.044–0.133); slope 1.980 (1.636–2.333) | **large**: through-origin p_eff absorbs a gap-independent offset; the gap-proportional part is consistent with p ≈ 2 |
| NC2 placebo | MBJ changes ε only through Δ | identification of p | median \|y\| ≫ 0 | 0.110 (0.082–0.121) — failed | **threat confirmed**: see S13 |
| PC1 (synthetic) | percentile CIs cover | inference | under-coverage | 0.81–0.84 coverage; bias −1 % of p | CIs too narrow by ≈ 0.02–0.03 in p; decision-relevant only near band edges (H1 is near an edge) |
| X1 δ variants (post hoc) | H2 not driven by subset or level | design choice | δ changes | 0.307–0.364 across subsets; **0.094 (0.069–0.117) with the cross-section at OPT level** | H2's magnitude depends on which DFT level defines the cross-sectional Moss slope |
| E1–E3 experimental variants (post hoc) | matching rules | polymorph/window | p_exp changes | 1.567–1.759 | H5 outcome unchanged |

## Multiplicity
Holm across H2–H5 (raw p 0.0005, 0.804, 0.996, 0.00025 → adjusted 0.0015, 1.0, 1.0, 0.0010). Sensitivity results carry no p-values.

## Unfavourable configurations retained
All variants are reported, including S2, S9, S13 and the OPT-level δ, which weaken the primary readings.

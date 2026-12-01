# Negative, null and failed findings (to be reported with the same prominence as positive ones)

| Finding | Numbers | Source |
|---|---|---|
| H1 could not be decided: the effective Penn exponent's CI straddles the upper edge of the f-sum (L2) band | p̂_eff,L = 2.522 (2.411–2.644); L2 [2.030, 2.556] | `results/raw/run_20261201T022312Z/04_h1/h1.json` |
| H3 rejected: super-Mossian residual not associated with within-material elasticity | ρ(r, b) = 0.017 (−0.020 to 0.053), n = 4,088 | `…/05_h2_h3_h4/h2_h3_h4.json` |
| H4 rejected: filled-d bracket reversed | p̂_F,A = 2.729 > p̂_L = 2.522; p_L − p_F,A = −0.208 (−0.358 to −0.059) | same |
| H5 not supported: experimental response exponent is not scissor-like | p̂_exp = 1.706 (1.463–1.974), above L1 [0.965, 1.328] | `…/06_experimental_h5/h5.json` |
| NC2 failed: TB-mBJ changes ε̄ at nearly unchanged gap | median \|y\| = 0.110 (0.082–0.121) vs pass < 0.02 | `…/03_nc2_nc3/nc2_nc3.json` |
| PC1 failed coverage | 0.838 / 0.810 / 0.812 vs 0.92–0.98 | `…/02_controls_calibration/pc1_summary_SYNTHETIC.csv` |
| κ edge-localisation signature absent (opposite trend) | Q5 − Q1 = −0.891 (−1.229 to −0.602) | `…/07_nc1_sensitivity/heterogeneity_trend.json` |
| No Penn-type correction of OPT permittivities beat raw TB-mBJ for experimental n | B4 − B2 = +1.55 pp (−0.37 to 2.52); B3 − B2 = +3.01 pp (1.64–4.64) | `…/06_experimental_h5/baselines_mdare.csv` |
| H2's meaningful size is level-dependent (post hoc) | δ(OPT-level cross-section) = 0.094 (0.069–0.117) < 0.15 | `results/tables/exploratory_x1_delta_variants.csv` |
| Experimental arm much smaller than planned (≤ 96 formulas expected) | 49 crystals; 15 with experimental gaps | `…/06_experimental_h5/h5.json` |
| v1.0-literal experimental matching used wrong-material data for MgO and ZrO2 | ε_exp(MgO) = 5.73 from an As2S3 file | `results/tables/experimental_matches_v1_0_literal.csv` |

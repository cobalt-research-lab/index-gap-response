# Study design

**Type:** retrospective, paired (within-material) database study with a cross-sectional comparison, an independent experimental validation arm, synthetic positive controls, and permutation/placebo negative controls.

**Material population:** inorganic 3D crystals in JARVIS-DFT with both OptB88vdW and TB-mBJ band gaps and dielectric tensors, non-magnetic, f-block-free, OPT gap ≥ 0.1 eV, MBJ−OPT ≥ 0.05 eV, 1 < ε < 100 (4,567 by probe count). Primary analysis set: light-element subset (861).

**Estimand (primary):** effective Penn exponent p_eff,L (slope of y on u through origin).
**Secondary:** δ = β_W − β_B (H2); Spearman ρ(r, b) (H3); ordering p_F,A < p_L < p_F,B (H4); p_eff − p_exp (H5).

**Endpoints:** y_i (primary outcome), u_i (exposure), r_i, b_i, ε_exp,i.

**Unit:** JARVIS entry; **clusters:** reduced formula. **Repeated measures:** tensor components (S1). **Near duplicates:** polymorphs clustered; S5 keeps one per formula. **Class imbalance:** oxides dominate; leave-one-family-out S11.

**Confounding control:** within-material design removes composition/structure/electron-density confounding for H1–H4; residual confounders (κ, c, valence miscount, local fields) handled by subset design (P_L), calibration (PC2), bracket (H4), sensitivity S7, heterogeneity S12. Causal language: we use "response of the computed permittivity to a gap change at fixed structure" for H1–H4; physical-world claims only through H5 and worded as associations.

**Validation:** (i) experimental arm (different source: measured indices; different "level": reality); (ii) different calculation method (DFPT with local fields) in S7; (iii) held-out chemical families (S11). Internal cross-validation is not used as external validation.

**Baselines/comparators:** Moss, Penn p = 2, scissor p = 1, raw OPT, raw MBJ (SAP §5).

**Sample-size / precision:** SAP §11.

**Interpretation criteria:** SAP §2–3 decision rules; physical vs statistical significance distinguished by the stated meaningful effect sizes.

**Timeline/compute:** all steps < 30 min CPU on the specified Mac; total budget ≤ 1 h including bootstraps (4,000 × 6 analyses) and PC2 (2,000 synthetic spectra × 3 limits, numerical KK on 4,000-point grids).

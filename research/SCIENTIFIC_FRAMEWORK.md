# Scientific framework

## 1. Question
How strongly does a crystal's electronic refractive index respond to its band gap when composition, structure and electron density are held fixed — and is the cross-material Moss trade-off between index and gap an intrinsic electronic-structure law or largely a correlation produced by chemistry?

## 2. Variables
- **Exposure (within material):** gap change Δ = E_g,M − E_g,O induced by replacing the OptB88vdW potential with the TB-mBJ potential on the *same* relaxed structure.
- **Outcome:** y = ln[(ε̄_O − 1)/(ε̄_M − 1)], the relative drop in electronic susceptibility (ε − 1 = n² − 1 at long wavelength).
- **Scale variable:** Penn gap E_P = ħω_p/√(ε̄_O − 1) from the valence-electron density (structure + composition).
- **Material descriptors (covariates/subgroups):** chemical family (oxide, fluoride, other halide, chalcogenide, pnictide/nitride, mixed-anion, intermetallic-like), light-element membership, filled-d membership, transition-metal (groups 3–10) membership, crystal system, number of atoms, OPT gap, ICSD tag, JARVIS dimensionality class.
- **Latent quantities:** matrix-element law p, spectral-spread factor c, rigidity κ (Mathematical formulation §2).
- **Measurement processes:** JARVIS IPA optics without local fields, η = 0.1 broadening, 3× empty bands, k-point convergence 0.001 eV; refractiveindex.info measured dispersion (various techniques: prism minimum deviation, ellipsometry, interferometry), fitted or tabulated.

## 3. Causal/structural diagram (in words)
Chemistry & structure → {electron density ω_p, JDOS shape (E_P/E_g), gap E_g} → ε∞.
Across materials, chemistry confounds the E_g → ε∞ association (back-door through ω_p and JDOS shape). Within a material, the OPT→MBJ switch changes the potential, which changes {E_g, transition energies, matrix elements} at fixed {structure, ω_p}; the back-door through ω_p is closed, but the potential also alters JDOS shape (κ) — an "instrument" that is not perfectly exclusive. We therefore speak of an *effective* within-material coupling, and we use the experimental arm (real materials vs OPT) as the bridge to physics.

## 4. Assumptions
A1 Both levels share the same atomic structure (verified from Choudhary 2018).
A2 Numerical settings (bands, broadening, k-points) are the same for both levels, so numerical errors largely cancel in y.
A3 IPA without local fields is used at both levels; the omission affects both similarly (checked in S7 with DFPT).
A4 Valence counting (Table 1) approximates the f-sum electron number in the light-element subset (no filled d shells; K/Ca 3p semicore excluded; S9 removes K, Ca).
A5 For matched experimental data, the matched JARVIS entry is the measured polymorph (polymorph rules in EXPERIMENT_PROTOCOL.md).
A6 Δ is treated as fixed (conditioning); its own dependence on screening (Fiorentini 1995; Skone 2014) does not bias the slope of y on u.

## 5. Competing explanations and how the design discriminates
| Explanation for the observed within-material response | Prediction | Test |
|---|---|---|
| f-sum-conserving rigid shift (local potential) | p_eff ≈ 2c | H1 band L2 |
| scissor-like position-matrix-element conservation | p_eff ≈ c | band L1 |
| naive eigenvalue-only shift | p_eff ≈ 3c | band L3 |
| edge-localized correction (κ < 1) | p_eff < 2c, more so when E_P ≫ E_g | heterogeneity of p_eff vs E_g/E_P (SAP S12) |
| MBJ changes ε by non-gap routes | y ≠ 0 at Δ ≈ 0 | placebo NC2 |
| valence miscount (filled d) | p_F,A < p_L < p_F,B | H4 |
| incomplete bands/truncation | f-sum violated; drift with E_g | trend of residuals with E_g (S12) |
| local-field omission | p changes when DFPT used | S7 |

## 6. Predictions (falsifiable)
P1 (H1): in the light-element subset, p_eff lies in the PC2-calibrated L2 band.
P2 (H2): the within-material slope β_W differs from the cross-sectional Moss slope β_B by ≥ 0.15 (two-sided; δ reported with CI either way).
P3 (H3): Spearman ρ(r, b) ≤ −0.2 (super-Mossian materials have stronger intrinsic coupling), against the density-route alternative.
P4 (H4): p_F,A ≤ p_L ≤ p_F,B.
P5 (H5): p_exp < p_eff (MBJ) by ≥ 0.3, with p_exp in or below the L1 band.

## 7. What each outcome would mean
- H1 supported: local gap-correcting potentials obey the fixed-oscillator-strength (Penn/WDD) law; Penn-type corrections of computed indices are justified *for local potentials*.
- H1 rejected towards L1 or below: the MBJ gap correction is edge-localized; Penn-type corrections over-correct.
- H2: δ ≈ 0 → the Moss trade-off is essentially intrinsic; δ < 0 (within steeper) → chemistry partly compensates (wide-gap compounds tend to have higher ω_p), so the intrinsic penalty is larger than Moss suggests; δ > 0 → chemistry exaggerates the trade-off and it is more breakable.
- H3 supported → JDOS concentration is the main super-Mossian route and those materials are intrinsically gap-sensitive (a design caution: their index will be most sensitive to gap-modifying perturbations such as temperature, alloying, quantum confinement).
- H5 supported → the experimental index–gap response is scissor-like; local-potential (MBJ-type) indices are biased low for wide-gap materials; experimental index data should be compared with L1-corrected semilocal values.
- Any rejection is informative and will be reported with the same prominence.

## 8. Comparison with established alternatives
Moss (n⁴E_g = const) implies d ln(ε) / d ln E_g = −1/2 (in ε, not ε − 1); Ravindra (linear n–E_g) and Hervé–Vandamme imply other cross-sectional slopes; WDD implies fixed Ed (p = 2 within material). These are compared as cross-sectional baselines in H2 and as predictors of experimental n in H5 (baselines B1–B6 in STATISTICAL_ANALYSIS_PLAN.md).

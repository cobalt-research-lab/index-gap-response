# Research freeze — v1.0

**Frozen:** 2026-11-30T21:45:18Z (UTC). **Status:** frozen before any confirmatory analysis; no statistic relating permittivity to band gap has been computed. This is a retrospective analysis plan, not a preregistration. Any later change must be versioned (v1.1, …) with timestamp, reason and whether it was made before or after seeing results; hypotheses will not be changed because results disappoint.
**Human review status:** NOT yet reviewed by a human. Required before execution (see provenance/HUMAN_VERIFICATION_REQUIREMENTS.md).

## Question
How strongly does a crystal's electronic refractive index respond to its band gap at fixed composition and structure, and how much of the cross-material Moss trade-off between index and gap is intrinsic rather than compositional?

## Hypotheses
- **Primary H1:** For same-structure OptB88vdW→TB-mBJ pairs in light-element crystals, the effective Penn exponent p_eff in ln[(ε_O−1)/(ε_M−1)] = p·ln(1+Δ/E_P) lies in the PC2-calibrated L2 band (nominal [1.8, 2.6]) — the fixed-oscillator-strength (f-sum-conserving) limit expected for local potentials.
- **Secondary H2:** The within-material slope β_W of ln(ε−1) on ln E_g differs from the cross-sectional (Moss-type) slope β_B by |δ| ≥ 0.15 (two-sided).
- **H3:** Super-Mossian residual r and within-material elasticity b are negatively correlated, Spearman ρ ≤ −0.2 (JDOS-concentration route).
- **H4:** p_F,A ≤ p_L ≤ p_F,B (filled-d valence bracket).
- **H5 (validation):** Against experimental indices, the OPT→experiment response exponent p_exp is smaller than p_eff (MBJ) by ≥ 0.3 and lies in or below the L1 (scissor-like) band.
- **Competing hypotheses:** L1 (p≈c, position-matrix-element conservation), L3 (p≈3c, naive), edge-localized correction (p_eff decreasing with E_P/E_g), non-gap MBJ effects (placebo y ≠ 0), electron-density route for super-Mossian behaviour (ρ(r,b) ≈ 0, ρ(r, ln ħω_p) > 0).
- **Null expectations:** H1 CI outside L2; δ CI within ±0.15 (equivalence) or spanning; ρ CI lower bound > −0.1; bracket violated; p_exp ≥ p_eff.

## Motivation and contribution
Moss-type rules steer searches for high-index, wide-gap photonic materials, but they are cross-material correlations confounded by chemistry. A same-structure change of exchange–correlation potential is a natural within-material experiment. Contribution: first database-scale estimate of intrinsic n–E_g coupling, mechanism discrimination among three matrix-element limits, a within/between decomposition of the Moss trade-off, a falsifiable super-Mossian prediction, and an experimental transfer test.

## Mathematical rationale
Penn/WDD with f-sum rule; limits L1–L3; c ≥ 1 distributed-spectrum factor; κ rigidity factor (MATHEMATICAL_FORMULATION.md).

## Target population
Inorganic 3D, non-magnetic, f-block-free crystals in JARVIS-DFT (2025-09-24) with OPT gap ≥ 0.1 eV and Δ ≥ 0.05 eV (≈4,567); primary subset light-element crystals (≈861). Experimental subset ≤ 96 formulas.

## Outcomes and estimand
Primary outcome y; primary estimand p_eff,L (OLS through origin). Secondary: δ, ρ(r,b), H4 ordering, p_eff − p_exp; baselines MdARE of n.

## Design
Retrospective paired database study + experimental validation + synthetic positive controls + permutation/placebo negative controls (STUDY_DESIGN.md).

## Data sources
JARVIS-DFT 3D `jdft_3d-9-24-2025.json.zip` (figshare file 64391379; SHA-256 f9e0a330…f7f5; CC BY 4.0); refractiveindex.info commit e6d15e364f70de1cad8a96a20f75689f2fba8b21 (SHA-256 fcfe11b5…5c3d; CC0); Matbench expt_gap (SHA-256 783e7d14…75b2; MIT). Details: DATA_ACCESS_AUDIT.md.

## Inclusion/exclusion
I1–I8 (EXPERIMENT_PROTOCOL.md §3); `ehull` not used; experimental matching rules §6.

## Statistics
SAP v1.0: cluster bootstrap by reduced formula (4,000), Holm across H2–H5, decision rules with stated meaningful effects; PC2-calibrated bands frozen before confirmatory steps.

## Validation
Experimental refractiveindex.info + Matbench gaps; DFPT local-field sensitivity; leave-one-family-out (VALIDATION_PROTOCOL.md).

## Confounding strategy
Within-material design; light-element subset; H4 bracket; PC2 calibration; S7; heterogeneity S12; placebo NC2.

## Falsification criteria
H1 falsified if the 95% CI of p_eff,L lies entirely outside the calibrated L2 band; H2 not supported if δ's 90% CI lies within ±0.15; H3 rejected if ρ's 95% CI lower bound > −0.1; H4 rejected if either bracket difference CI includes ≤ 0; H5 rejected if CI of p_eff − p_exp includes 0. Whole-study warning signs: NC1 fails (pairing carries no signal), NC2 median |y| ≥ 0.02, NC3 < 0.9, PC1 bias ≥ 0.05.

## Meaningful effect sizes
Δp ≥ 0.3; |δ| ≥ 0.15; |ρ| ≥ 0.2; bracket differences > 0; MdARE improvement ≥ 1 percentage point.

## Closest prior work and novelty distinction
Levine & Allan 1989 (10.1103/PhysRevLett.63.1719): scissor response for Si/Ge only. Choudhary et al. 2018 (10.1038/sdata.2018.82): OPT vs MBJ accuracy, not response law. Naccarato et al. 2019 (10.1103/PhysRevMaterials.3.044602): cross-material only. Also Raza et al. 2026 (arXiv:2602.16247), Doiron 2022 (10.1002/adom.202201084), Wemple & DiDomenico 1971 (10.1103/PhysRevB.3.1338). Novelty class B (NOVELTY_AUDIT.md).

## Integrity considerations
No fabricated data; synthetic data labelled; DFT results described as computations; experimental arm small and reported as such; all failures reported; AI generation of hypotheses disclosed.

## Safe claims (if supported)
"Across N same-structure pairs, the computed electronic permittivity responds to a TB-mBJ gap change with an effective exponent of p̂ (95% CI …)"; "the within-material slope differs/does not differ from the cross-material Moss slope by …"; "in M matched crystals, experimental permittivities are consistent with …".

## Claims to avoid
That TB-mBJ represents physical gap changes; device performance; causal claims about real materials beyond the experimental arm; generalization to magnetic, f-electron, 2D or metallic systems; absolute novelty; "no effect" from non-significant results.

## Version
v1.0 (this file). Companion frozen files: SCIENTIFIC_FRAMEWORK.md, MATHEMATICAL_FORMULATION.md, STUDY_DESIGN.md, EXPERIMENT_PROTOCOL.md, STATISTICAL_ANALYSIS_PLAN.md, VALIDATION_PROTOCOL.md, DATASET_SELECTION.md, DATA_DICTIONARY.md, ETHICS_AND_DATA_GOVERNANCE.md, DATA_ACCESS_AUDIT.md. SHA-256 of these files at freeze: `research/FREEZE_HASHES.txt`.

## Items needing human approval
Acceptance of the below-bar originality/significance (77.5/100); AI-generated hypotheses and journal AI policy; Sidekick-unavailable citation verification; whether to prefer a superconductors topic instead (best option scored 59.0).

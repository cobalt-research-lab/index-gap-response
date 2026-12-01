# Limitations (ordered by consequence)

1. **No human scientific review before or after execution (status at the v1.2 release, 2026-12-01).** The topic, hypotheses, derivations, protocol, code, results and interpretation were produced by an AI agent; the freeze's human-review precondition was not met (provenance/SCIENTIFIC_DECISION_LOG.md #12). All items in provenance/HUMAN_VERIFICATION_REQUIREMENTS.md remain open.
2. **The OPT→TB-mBJ contrast is not a pure gap perturbation** (NC2 failed; S13 offset). The primary estimand p_eff therefore mixes the gap response with non-gap changes; H1 is inconclusive and sensitive to specification (1.98–3.03).
3. **Computed, not physical, within-material response.** H1–H4 describe how two DFT approximations differ on fixed structures (IPA, no local fields, no excitons, η = 0.1 eV broadening, 3× empty bands). They are not measurements of how a real crystal's index changes when its gap changes.
4. **Level dependence of H2.** δ = 0.357 at the MBJ level but 0.094 at the OPT level (post hoc); the "intrinsic vs compositional" split is defined relative to the cross-sectional gap scale.
5. **Small, selected experimental arm.** 49 crystals (15 with experimental gaps), skewed to mid-gap semiconductors and halides: the frozen WDD rules exclude crystals with E_ref < 1.5 eV and most wide-gap fluorides/oxides (R² < 0.98 from infrared-phonon curvature). Measurement technique, temperature (283–303 K) and sample quality vary by page.
6. **Polymorph assignment.** The frozen lowest-formation-energy rule assigns non-ambient polymorphs for ≥ 12 of 49 crystals; corrections were explored post hoc by AI assignment (not human-verified).
7. **Upstream data errors.** refractiveindex.info catalogue entries pointing to other materials' files (A-18) and implausible JARVIS MBJ gaps (> 12 eV in 5 entries) were found; others may remain.
8. **Inference.** PC1 shows percentile CIs under-cover (0.81–0.84) because of valence-count error; CIs for p_eff should be read as ≈0.02–0.03 too narrow. Bootstrap p-values are approximate. Clustering is by reduced formula only.
9. **Valence counting.** ħω_p uses a free-electron f-sum with a fixed valence table; S9 (drop K, Ca) moves p̂_L to 2.84, so even the light-element subset is not free of counting ambiguity.
10. **Post-hoc amendments after seeing results** (A-18–A-24). The primary H5 uses integrity fixes made after the v1.0 H5 estimate was seen; both are reported and the verdict is unchanged.
11. **Scope.** Non-magnetic, f-block-free, 3D, gap ≥ 0.1 eV inorganic crystals in one database release; no magnetic, f-electron, 2D, metallic or amorphous materials.
12. **Novelty.** The class-B novelty rating rests on targeted searches; absolute novelty is not claimed.

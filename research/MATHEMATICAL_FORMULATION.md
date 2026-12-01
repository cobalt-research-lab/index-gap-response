# Mathematical formulation

All energies in eV, volumes in Å³, permittivities dimensionless (relative). Natural logarithms.

## 1. Observables per material i (JARVIS entry)
| Symbol | Definition | Source field / formula |
|---|---|---|
| ε̄_O,i, ε̄_M,i | isotropic electronic permittivity at level O (OptB88vdW) and M (TB-mBJ): trace/3 of the static IPA tensor | (epsx+epsy+epsz)/3; (mepsx+mepsy+mepsz)/3 |
| E_g,O,i, E_g,M,i | Kohn–Sham band gaps | `optb88vdw_bandgap`, `mbj_bandgap` |
| Δ_i | gap change E_g,M − E_g,O | — |
| V_i | cell volume | \|det(lattice_mat)\| |
| N_v,i | valence electrons per cell, convention A (Table 1) | Σ_atoms n_val(Z) |
| n_e,i | valence electron density N_v/V (Å⁻³) | — |
| ħω_p,i | valence plasma energy = 37.13 eV·√(n_e/Å⁻³) | ħ√(n_e e²/(ε₀ m_e)) (constant 37.1324 from CODATA values) |
| E_P,i | Penn gap at level O: ħω_p/√(ε̄_O − 1) | Penn 1962 |
| u_i | ln(1 + Δ_i/E_P,i) | dimensionless "relative shift of the mean transition energy" |
| y_i | ln[(ε̄_O − 1)/(ε̄_M − 1)] | dimensionless index response |

Table 1 (convention A, "sp valence"): H 1; Li 1, Be 2, B 3, C 4, N 5, O 6, F 7; Na 1, Mg 2, Al 3, Si 4, P 5, S 6, Cl 7; K 1, Ca 2; groups 3–10 = group number (Sc 3, Ti 4, V 5, Cr 6, Mn 7, Fe 8, Co 9, Ni 10; Y 3, Zr 4, Nb 5, Mo 6, Tc 7, Ru 8, Rh 9, Pd 10; La 3, Hf 4, Ta 5, W 6, Re 7, Os 8, Ir 9, Pt 10); group 11 = 1 (Cu, Ag, Au); group 12 = 2 (Zn, Cd, Hg); groups 13–17 of periods 4–6 = group − 10 (Ga 3, Ge 4, As 5, Se 6, Br 7, In 3, Sn 4, Sb 5, Te 6, I 7, Tl 3, Pb 4, Bi 5); Rb, Cs 1; Sr, Ba 2. Convention B (Van Vechten upper bound): add 10 for every atom of Cu, Zn, Ga, Ge, As, Se, Br, Ag, Cd, In, Sn, Sb, Te, I, Au, Hg, Tl, Pb, Bi (filled d¹⁰ shell counted). Noble gases and f-block elements are excluded by design.

## 2. Response law and its three limits
Within the independent-particle approximation, ε1(0) − 1 = (2/π) ∫₀^∞ ε2(ω)/ω dω. Consider a gap-correcting change that moves every interband transition energy E → E + Δ. Writing ε2(ω) ∝ Σ |⟨c|p|v⟩|²/ω² δ(E_cv − ω), the shifted spectrum is ε2′(ω) = ε2(ω − Δ)·g(ω) with

| Limit | Conserved quantity | g(ω) | Single-oscillator result |
|---|---|---|---|
| L1 | position matrix elements ⟨c|r|v⟩ (non-local scissor with Ward-identity renormalization; Levine & Allan 1989) | 1 | (ε−1)/(ε′−1) = (1+Δ/E)¹ |
| L2 | oscillator strength / TRK f-sum ∫ω ε2 dω = (π/2)ω_p² (any **local** potential with complete bands) | (ω−Δ)/ω | (1+Δ/E)² |
| L3 | momentum matrix elements (naive eigenvalue-only correction) | ((ω−Δ)/ω)² | (1+Δ/E)³ |

Hence the model
  **y_i = p · u_i + e_i**, (1)
with p ∈ {1, 2, 3} for the three limits. Both OptB88vdW and TB-mBJ are local multiplicative potentials, so if the band set is complete and the shift rigid, the f-sum rule fixes total oscillator strength and **L2 (p = 2) is the theoretical expectation for the OPT→MBJ contrast**; the non-local quasiparticle physics of real materials is closer to L1 (Levine–Allan).

### 2.1 Distributed spectra: the c factor
For a distributed ε2, define the weight w(E) ∝ ε2(E)/E (normalized). Then ε − 1 ∝ ⟨1⟩, ω_p² ∝ ⟨E²⟩, so E_P = ⟨E²⟩_w^{1/2}. To first order in Δ:
  y ≈ p Δ ⟨1/E⟩_w,  u ≈ Δ/⟨E²⟩_w^{1/2},
so the estimable slope is **p_eff = p · c**, with c = ⟨1/E⟩_w ⟨E²⟩_w^{1/2} ≥ 1 (Jensen; c = 1 for a single oscillator). Typical c is expected in 1.0–1.3; positive control PC2 measures it on synthetic spectra and fixes the interpretation bands before any confirmatory analysis (rule in STATISTICAL_ANALYSIS_PLAN.md §4).

### 2.2 Non-rigid shifts: the κ factor
If the mean transition energy shifts by κΔ (κ < 1 when the correction is concentrated at the band edge), p_eff = p·c·κ to first order. The design cannot separate κ from p within one level pair; it brackets them (Section 5 of SCIENTIFIC_FRAMEWORK.md). This is why the claim is about an *effective* exponent.

### 2.3 Check against published numbers (arithmetic, not new data)
Levine & Allan (Si): (13.1−1)/(11.3−1) = 1.175 (L1-type correction) and (13.1−1)/(8.4−1) = 1.635 ≈ 1.175³ = 1.62 (L3), as Eq. (1) requires for p = 1 and 3 with the same u. The experimental value 11.7 gives (13.1−1)/(11.7−1) = 1.131 → p_eff,exp ≈ ln 1.131/ln 1.175 = 0.76.

## 3. Within/between decomposition (H2)
Panel with two "periods" j ∈ {O, M}: Y_ij = ln(ε̄_ij − 1), X_ij = ln E_g,ij.
- Within (first-difference) estimator: β_W = Σ_i ΔY_i ΔX_i / Σ_i ΔX_i², ΔY_i = Y_iM − Y_iO = −y_i, ΔX_i = ln(E_g,M/E_g,O).
- Between estimator at the M level (closest to experimental gaps): β_B from OLS of Y_iM on X_iM across materials (with intercept).
- Estimand δ = β_W − β_B (Mundlak/Hausman logic: equality ⇔ the cross-sectional Moss slope equals the intrinsic slope).
- Penn decomposition of the cross-section: Y = 2 ln ħω_p − 2 ln E_P ⇒ β_B = 2 b(ln ħω_p | X) − 2 b(ln E_P | X), where b(·|X) are cross-sectional slopes; reported descriptively to show which channel carries the Moss trend.

## 4. Super-Mossian prediction (H3)
r_i = residual of Y_iM from the β_B fit (positive = super-Mossian). Within-material elasticity b_i = ΔY_i/ΔX_i (defined for Δ_i ≥ 0.3 eV). From Eq. (1) with small Δ, b_i ≈ −p c E_g,O/E_P,i. Route J (JDOS concentration, Raza/Doiron): r_i > 0 because E_P/E_g is small ⇒ b_i more negative ⇒ **Spearman ρ(r, b) < 0**. Route D (high electron density): r_i > 0 because ħω_p is large ⇒ ρ(r, b) ≈ 0 and ρ(r, ln ħω_p) > 0. Noise note: r_i (M level) and b_i share ε̄_M with opposite effects (noise pushes ρ positive), so a negative ρ cannot be produced by shared noise (conservative).

## 5. Filled-d bracket (H4)
p_eff estimated in the filled-d subgroup F with convention A (p_F,A) and B (p_F,B). Undercounting electrons (A) lowers ħω_p ⇒ lowers E_P ⇒ raises u ⇒ lowers the slope; overcounting (B) does the opposite. If the light-subset law is universal and the true effective electron count lies between A and B (Van Vechten D between 1 and the full d count), then **p_F,A ≤ p_L ≤ p_F,B**.

## 6. Experimental transfer (H5)
For matched crystals with experimental ε_exp (refractiveindex.info, extrapolated to E → 0 below the gap), y_exp,i = ln[(ε̄_O − 1)/(ε_exp − 1)], u_exp,i = ln(1 + (E_ref − E_g,O)/E_P,i), E_ref = MBJ gap (V2, primary) or Matbench experimental gap (V1). Slope p_exp from Eq. (1). Prediction: p_exp < p_eff (MBJ), consistent with L1-like physics plus error cancellation (Si: 0.76).

## 7. Extraction of ε_exp (WDD extrapolation)
For each eligible refractiveindex.info page, compute n(E) on a grid of 20 photon energies in [E_lo, E_hi] = [max(0.5 eV, page minimum), min(0.6·E_ref, 3.1 eV, page maximum)] (require E_hi − E_lo ≥ 0.4 eV); fit 1/(n²−1) = a − b E² by least squares (WDD linearization: a = E0/Ed, b = 1/(E0 Ed)); ε_exp = 1 + 1/a. Uniaxial: ε = (2ε_o + ε_e)/3; biaxial: mean of three. Reject fits with b ≤ 0 or R² < 0.98. Material value = median over eligible pages.

## 8. Identifiability and failure conditions
- p is identified from variation in u (Δ/E_P spans ≈ 0.02–0.5 by construction); u near 0 contributes nothing (Δ ≥ 0.05 eV filter).
- Identification fails if MBJ changes ε by mechanisms unrelated to Δ: tested by placebo NC2 (Δ < 0.05 eV).
- p and κ, c are not separately identified (Section 2.1–2.2): claims are about p_eff and its comparison across subsets and with experiment.
- Numerical stability: ε̄ − 1 > 0 guaranteed by the ε > 1 validity filter; u > 0 since Δ > 0.
- Dimensional check: u, y dimensionless; E_P in eV from ħω_p (eV) and √(ε−1) (dimensionless).

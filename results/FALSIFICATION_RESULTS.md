# Falsification results (freeze "Falsification criteria"; spec §23)

| Criterion (frozen) | Observed | Falsified? |
|---|---|---|
| H1 falsified if the 95 % CI of p_eff,L lies entirely outside the calibrated L2 band | CI 2.411–2.644 vs L2 [2.030, 2.556]: overlaps the upper edge | **No (inconclusive)** — but L1 and L3 bands are both excluded |
| H2 not supported if δ's 90 % CI lies within ±0.15 | 90 % CI 0.331–0.382 | No — H2 supported (with the level caveat: OPT-level δ = 0.094, exploratory) |
| H3 rejected if ρ's 95 % CI lower bound > −0.1 | −0.020 | **Yes — H3 falsified** |
| H4 rejected if either bracket-difference CI includes ≤ 0 | p_L − p_F,A: −0.358 to −0.059 (entirely ≤ 0) | **Yes — H4 falsified** (ordering reversed) |
| H5 rejected if the CI of p_eff − p_exp includes 0 | 0.669–1.178 | No; but H5's second condition (p_exp at or below L1) fails → **not supported** |
| Warning: NC1 fails (pairing carries no signal) | passes in P_L and P_all | no warning |
| Warning: NC2 median \|y\| ≥ 0.02 | 0.110 | **warning triggered** |
| Warning: NC3 < 0.9 | 0.987 | no warning |
| Warning: PC1 bias ≥ 0.05 | max \|bias\| 0.028 | no warning (coverage criterion failed separately) |

## Competing hypotheses (freeze list)
| Competitor | Prediction | Observed | Status |
|---|---|---|---|
| L1 (p ≈ c, position matrix elements) for OPT→MBJ | p_eff in [0.965, 1.328] | 2.522 | rejected for OPT→MBJ |
| L3 (p ≈ 3c, naive) | p_eff in [3.096, 3.784] | 2.522 (S2 subset 3.031) | rejected for the primary set; not for every subset |
| Edge-localised correction (κ < 1) | p_eff decreasing with decreasing E_g/E_P | opposite trend | not supported |
| Non-gap MBJ effects | y ≠ 0 at Δ ≈ 0 | NC2 median \|y\| 0.110; S13 intercept 0.088 | **supported** (as a threat to H1's interpretation) |
| Electron-density route for super-Mossian behaviour | ρ(r, b) ≈ 0 and ρ(r, ln ħω_p) > 0 | ρ(r, b) = 0.017; ρ(r, ln ħω_p) = 0.041 (−0.003 to 0.088) | first part consistent, second inconclusive; neither route has support |
| Valence miscount explains filled-d differences | p_F,A ≤ p_L ≤ p_F,B | p_F,A > p_L | rejected |

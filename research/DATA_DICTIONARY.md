# Data dictionary

| Variable | Physical definition | Units | Source field / derivation | Transformation | Missing-data treatment | Limitations |
|---|---|---|---|---|---|---|
| jid | JARVIS entry id | — | `jid` | — | — | — |
| formula | reduced formula | — | `atoms.elements` counts, gcd-reduced | — | — | polymorphs share formula |
| spg | space-group number | — | `spg_number` (string) | int | — | — |
| dim_class | JARVIS dimensionality label | — | `dimensionality` | — | "na" excluded | "intercalated ion" = 3D crystal |
| magmom | total magnetic moment | μB/cell | `magmom_outcar` | abs | missing → excluded | — |
| icsd | ICSD identifier(s) | — | `icsd` | non-empty flag | — | sensitivity only |
| Eg_O | OptB88vdW Kohn–Sham gap | eV | `optb88vdw_bandgap` | float | — | underestimates experiment |
| Eg_M | TB-mBJ gap on OPT structure | eV | `mbj_bandgap` | float from string | "na" → excluded | errors >20 % for some |
| eps_O_x,y,z | OPT static electronic permittivity (IPA, no LFE, interband) | — | `epsx`,`epsy`,`epsz` | — | — | broadening 0.1, finite bands |
| eps_M_x,y,z | MBJ counterpart | — | `mepsx`,`mepsy`,`mepsz` | float from string | "na" → excluded | same |
| eps_O, eps_M | isotropic averages | — | mean of three | — | — | — |
| eps_DFPT | OPT DFPT electronic permittivity (with LFE) | — | `dfpt_piezo_max_dielectric_electronic` | float | missing → not in S7 | "max" component in JARVIS naming; treated as reported |
| E_form | formation energy | eV/atom | `formation_energy_peratom` | — | — | used only for polymorph choice |
| V | cell volume | Å³ | `atoms.lattice_mat` | |det| | — | — |
| Nv_A, Nv_B | valence electrons per cell (conventions A, B) | e | Table 1 | sum | element not in table → excluded | d-electron ambiguity |
| hbar_wp | valence plasma energy | eV | 37.1324·√(Nv/V) | — | — | free-electron f-sum approximation |
| E_P | Penn gap at OPT level | eV | hbar_wp/√(eps_O−1) | — | — | average-gap concept |
| Delta | gap change | eV | Eg_M − Eg_O | — | — | — |
| u | ln(1+Δ/E_P) | — | — | — | — | — |
| y | ln[(eps_O−1)/(eps_M−1)] | — | — | — | — | — |
| r | super-Mossian residual | — | residual of ln(eps_M−1) on ln Eg_M | OLS | — | depends on fit form |
| b | within-material elasticity | — | −y/ln(Eg_M/Eg_O) | Δ ≥ 0.3 eV only | — | noisy at small Δ |
| family | anion family | — | rules in EXPERIMENT_PROTOCOL §2 | — | — | heuristic |
| eps_exp | experimental electronic permittivity (E→0, below gap) | — | refractiveindex.info pages, WDD extrapolation | median over pages | no eligible page → excluded | technique/sample heterogeneity |
| Eg_exp | experimental gap | eV | Matbench `gap expt` | by reduced formula | missing → V1 excluded | optical vs fundamental mix; polymorph-blind |

# Dataset selection

| Need | Chosen source | Why | Alternatives considered (and why not) |
|---|---|---|---|
| Same-structure pairs of (gap, ε∞) at two levels of theory | **JARVIS-DFT 3D, 2025-09-24 release** (OPT and TB-mBJ) | Only open database with two gap-changing levels computed on *identical* relaxed structures for >10⁴ crystals; CC BY 4.0; 48 MB | Materials Project PBE DFPT (needs API key; PBE only); Petousis 2017 (PBE only, 1,056); Alexandria (no dielectric); HSE gaps in JARVIS (56 entries, no ε) |
| Third calculation level for local-field sensitivity | JARVIS `dfpt_piezo_max_dielectric_electronic` (OPT DFPT, includes local fields; 4,809) | Same structures, same functional, different response method | none needed |
| Independent experimental refractive indices | **refractiveindex.info** at commit e6d15e3 (CC0) | Largest open, curated, citable (Polyanskiy 2024 Sci Data) collection; full dispersion allows extrapolation to ε∞ | Handbook of Optical Constants (not open); SciGlass (glasses, not crystals) |
| Experimental band gaps | **Matbench expt_gap** (MIT; Zhuo 2018 data) | Open, small, citable | Borlido 2019 set (structure-resolved, but no open machine-readable copy found); literature compilation by hand (not reproducible within scope) |

Population: inorganic, three-dimensional, non-magnetic, f-block-free crystals with OPT gap ≥ 0.1 eV and MBJ−OPT gap change ≥ 0.05 eV (4,567 by probe count). Primary analysis subset: light-element compounds (861) where valence-electron counting for the plasma energy is unambiguous. Experimental validation: crystals with refractiveindex.info bulk data matching an eligible JARVIS entry (≤ 96 formulas; final count after polymorph rules in COHORT_CONSTRUCTION during execution).

Unit of analysis: one JARVIS entry (jid). Clustering: reduced formula (polymorphs) for all intervals; chemical family (anion class) for leave-family-out checks.

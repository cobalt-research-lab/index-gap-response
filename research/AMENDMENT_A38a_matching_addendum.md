# Amendment A-38a: polymorph-matching addendum to A-38

Timing: **after the A-38 freeze (2026-12-01T07:26:33Z), after a first dry run of the matching step, before any A-38 result.** The dry run showed only which JARVIS entries the units were matched to (match flow and the overlap list with the frozen 49). The dry run also printed the n_D→ε∞ calibration of A-38 §2 (r and its leave-one-out error), which compares measured indices with each other only. No statistic involving ε∞ against gaps, against DFT values or against any hypothesis had been computed. The UTC time and SHA-256 of this file are in `research/FREEZE_HASHES_A38.txt`.

## Implementation corrections (no change to the plan's intent; applied to every A-38 set)

1. **ICSD flag bug.** The derived JARVIS table stores `icsd` as True/False. The dry run treated the string "False" as a non-empty ICSD field, so step 3 of A-38 §3 (ICSD preference) was a no-op. Fixed: an entry is ICSD-tagged when the field is True.
2. **Formula parser.** Shannon 2017 measured formulas with a trailing polymorph tag ("KNO3-alpha", "Ca2SiO4-beta") failed to parse. The tag (-alpha, -beta, -gamma, -delta) is moved to the name text before parsing. Doped specimens (":Ce", ":Nd") still fail to parse and stay excluded.

## Matching additions (plan changes; labelled A-38a)

The dry run showed that A-38 §3 accepts a single remaining P_all candidate as "P-resolved" for sources that give no molar volume (refractiveindex.info). That accepted the CsCl-type (spg 221) entries for NaCl, KF and RbF, because the rock-salt entries are absent from P_all (they fail the inclusion rules). The same failure mode was found in the frozen arm (A-22). Two rules are added:

3. **Ground-state check.** For a unit whose assignment used neither a keyword, nor a volume match, nor rule 4 below, compare the matched entry's `formation_energy_peratom` with the lowest value among **all** JARVIS-DFT 3D entries of the same reduced formula (full database, 93,902 entries; `scripts/expt2/jarvis_ground_states.py`). If the matched entry lies more than 25 meV/atom above that minimum, the unit is flagged P-ambiguous (tier Q3): a clearly more stable polymorph exists outside P_all and nothing shows that the measured crystal is the matched one.
4. **Cross-source volume resolution.** For a unit without a polymorph keyword, if the Shannon 2017 and Nezamabadi 2025 rows of the same formula that were assigned by a volume match point to exactly one JARVIS entry, and that entry is among the unit's candidates (after the keyword and optical-class steps), the unit is assigned to that entry with status P-resolved (rule `cross_source_volume`). Rationale: unlabelled ambient-condition measurements of one compound are taken to be the same ambient polymorph, and the volume-bearing sources identify it.

## Reporting

The primary analysis set S_primary is built with A-38a. The set built exactly as frozen in A-38 (with corrections 1 and 2 only) is reported alongside as **S_asfrozen**, for every analysis, with equal prominence. Decision rules, tiers, analyses and thresholds of A-38 §2, §4–§6 are unchanged.

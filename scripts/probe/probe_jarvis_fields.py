"""Data-access probe (non-confirmatory): list keys and count non-missing values for fields the
frozen hypothesis needs. Does NOT compute any relationship between dielectric constants and gaps."""
import json, sys, zipfile, collections
zp = sys.argv[1]
with zipfile.ZipFile(zp) as z:
    name = z.namelist()[0]
    data = json.loads(z.read(name))
print("n_entries", len(data))
keys = list(data[0].keys())
print("keys", keys)
want = ["optb88vdw_bandgap", "mbj_bandgap", "hse_gap", "epsx", "epsy", "epsz", "mepsx", "mepsy", "mepsz",
        "dfpt_piezo_max_dielectric_electronic", "dfpt_piezo_max_dielectric", "spillage", "magmom_oszicar", "magmom_outcar",
        "formula", "spg_number", "atoms", "nat", "jid", "func", "encut", "kpoint_length_unit", "ehull", "dimensionality", "typ"]
def ok(v):
    return v not in (None, "na", "NA", "", [], {}) and not (isinstance(v, float) and v != v)
cnt = collections.Counter()
for d in data:
    for k in want:
        if k in d and ok(d[k]):
            cnt[k] += 1
for k in want:
    print(f"{k:40s} present_in_keys={k in data[0]}  non_missing={cnt[k]}")
# joint availability needed for primary analysis (count only)
joint = sum(1 for d in data if all(ok(d.get(k)) for k in ["optb88vdw_bandgap","mbj_bandgap","epsx","epsy","epsz","mepsx","mepsy","mepsz"]))
print("joint OPT+MBJ gaps and eps tensors non-missing:", joint)
ex = data[0]
print("example atoms keys:", list(ex["atoms"].keys()) if isinstance(ex.get("atoms"), dict) else type(ex.get("atoms")))
print("example types:", {k: type(ex.get(k)).__name__ for k in want if k in ex})

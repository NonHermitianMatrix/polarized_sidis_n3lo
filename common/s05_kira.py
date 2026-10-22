#!/usr/bin/env python3
"""s05 steps C2/C3. prepare: finish Kira configs (cut lines, kinematics) and write job files for every
family whose denominators contain all its cut lines (the others vanish in reverse unitarity);
count: collect master integrals per family. Usage: s05_kira.py prepare|count"""
import json, os, re, sys
RES = "/u/home/r/rushil/polarized_sidis_n3lo/common/s05_result"
KDIR = "/u/scratch/r/rushil/polarized_sidis_n3lo_work/s05_kira"
fams = json.load(open(os.path.join(RES, "kira_families.json")))
need = {"RR": 3, "RV": 2}
def fdir(f): return os.path.join(KDIR, f["kind"], f["family"])
if sys.argv[1] == "prepare":
    keep, drop = [], []
    for f in fams:
        (keep if len(f["cut_indices"]) == need[f["kind"]] else drop).append(f)
    for f in keep:
        d = fdir(f); c = os.path.join(d, "config")
        kin = open(os.path.join(c, "kinematics.yaml")).read()
        kin = re.sub(r"\n\s*momentum_conservation:.*", "", kin)
        if "symbol_to_replace_by_one" not in kin:
            kin = kin.rstrip("\n") + "\n  symbol_to_replace_by_one: Q2\n"
        open(os.path.join(c, "kinematics.yaml"), "w").write(kin)
        fam = open(os.path.join(c, "integralfamilies.yaml")).read()
        if "cut_propagators" not in fam:
            fam = fam.rstrip("\n") + "\n    cut_propagators: [%s]\n" % ", ".join(map(str, f["cut_indices"]))
        open(os.path.join(c, "integralfamilies.yaml"), "w").write(fam)
        sec = re.search(r"top_level_sectors: \[(b[01]+)\]", fam).group(1)
        r, s = f["denominators"] + 1, 1
        job = ("jobs:\n  - reduce_sectors:\n      reduce:\n        - {topologies: [%s], sectors: [%s], r: %d, s: %d}\n"
               "      select_integrals:\n        select_mandatory_recursively:\n          - {topologies: [%s], sectors: [%s], r: %d, s: %d}\n"
               "      run_initiate: true\n      run_triangular: true\n      run_back_substitution: true\n"
               % (f["family"], sec, r, s, f["family"], sec, r, s))
        open(os.path.join(d, "job.yaml"), "w").write(job)
    open(os.path.join(KDIR, "families_to_run.txt"), "w").write("\n".join(fdir(f) for f in keep) + "\n")
    json.dump({"kept": len(keep), "dropped_vanishing": [f["family"] for f in drop]},
              open(os.path.join(RES, "kira_prepare.json"), "w"), indent=1)
    print("TOOL kira prepare kept=%d dropped_vanishing=%d" % (len(keep), len(drop)))
else:
    out, fails = [], []
    for f in fams:
        if len(f["cut_indices"]) != need[f["kind"]]: continue
        lf = os.path.join(fdir(f), "kira.log")
        hits = [l for l in (open(lf).read().splitlines() if os.path.exists(lf) else [])
                if l.startswith("Number of master integrals:")]
        if not hits: fails.append(f["family"]); continue
        n = int(hits[0].split(":")[1])
        out.append(dict(kind=f["kind"], family=f["family"], denominators=f["denominators"], masters=n))
    json.dump(dict(families=out, failed=fails), open(os.path.join(RES, "masters.json"), "w"), indent=1)
    for k in ("RR", "RV"):
        ms = [o["masters"] for o in out if o["kind"] == k]
        print("TOOL %s reduced=%d masters_total=%d max_per_family=%d" % (k, len(ms), sum(ms), max(ms or [0])))
    print("GATE kira_all_reduced", "PASS" if not fails else "FAIL (%d)" % len(fails))

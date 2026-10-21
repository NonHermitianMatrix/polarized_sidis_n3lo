#!/usr/bin/env python3
"""s01 gates 1-3 and manifest. Args: reference checkout, result dir."""
import hashlib, json, os, subprocess, sys
REF, RES = sys.argv[1], sys.argv[2]
PIN = "4b61b3635f22ed62b51a89075c2873019c6ae421"
POL = os.path.join(REF, "polarized_SIDIS")
head = subprocess.run(["git", "-C", REF, "rev-parse", "HEAD"], stdout=subprocess.PIPE, stderr=subprocess.PIPE, universal_newlines=True).stdout.strip()
def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()
manifest, pointers = {}, []
for d, _, fs in os.walk(POL):
    for f in fs:
        p = os.path.join(d, f)
        if os.path.islink(p) and not os.path.exists(p):
            continue
        rel = os.path.relpath(p, POL)
        with open(p, "rb") as fh:
            if fh.read(40).startswith(b"version https://git-lfs.github.com/spec"):
                pointers.append(rel)
        manifest[rel] = dict(size=os.path.getsize(p), sha256=sha(p))
bad, checked, other = [], 0, []
for rel in [r for r in manifest if r.endswith("s15_execution.json")]:
    rec = json.load(open(os.path.join(POL, rel)))
    for path, digest in rec.get("result_sha256", {}).items():
        if "/s15_result/" not in path:          # intermediates (e.g. s15_scheme_result) are not all published
            other.append(dict(path=path, published=path in manifest,
                              match=manifest.get(path, {}).get("sha256") == digest))
            continue
        checked += 1
        if manifest.get(path, {}).get("sha256") != digest:
            bad.append(path)
gates = {"head_pinned": head == PIN, "no_lfs_pointers": not pointers, "s15_hashes_match": checked > 0 and not bad}
json.dump(manifest, open(os.path.join(RES, "manifest.json"), "w"), indent=0, sort_keys=True)
json.dump(dict(head=head, n_files=len(manifest), lfs_pointers=pointers[:50], n_pointers=len(pointers),
               s15_hashes_checked=checked, s15_hash_mismatches=bad, s15_intermediate_entries_not_gated=other, gates=gates),
          open(os.path.join(RES, "checks.json"), "w"), indent=1)
for g, ok in gates.items():
    print("GATE", g, "PASS" if ok else "FAIL")
print("TOOL files=%d pointers=%d s15_hashes_checked=%d" % (len(manifest), len(pointers), checked))
sys.exit(0 if all(gates.values()) else 1)

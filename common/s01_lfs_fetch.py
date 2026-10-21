#!/usr/bin/env python3
"""s01 step 1: replace Git-LFS pointer files under polarized_SIDIS with their objects, fetched through
the GitHub LFS batch API and verified against the pointer's sha256 and size. Arg: polarized_SIDIS path."""
import hashlib, json, os, sys, urllib.request
from multiprocessing.pool import ThreadPool
POL = sys.argv[1]
API = "https://github.com/NonHermitianMatrix/SIDIS_dsigma_till_NLO.git/info/lfs/objects/batch"
HDR = {"Accept": "application/vnd.git-lfs+json", "Content-Type": "application/vnd.git-lfs+json"}
ptrs = {}
for d, _, fs in os.walk(POL):
    for f in fs:
        p = os.path.join(d, f)
        if os.path.islink(p):
            continue
        with open(p, "rb") as fh:
            head = fh.read(300)
        if head.startswith(b"version https://git-lfs.github.com/spec"):
            kv = dict(l.split(" ", 1) for l in head.decode().splitlines() if " " in l)
            oid = kv["oid"].split(":", 1)[1]
            ptrs.setdefault(oid, (int(kv["size"]), []))[1].append(p)
print("PROGRESS lfs pointers=%d objects=%d bytes=%d" % (sum(len(v[1]) for v in ptrs.values()), len(ptrs),
      sum(v[0] for v in ptrs.values())), flush=True)
def batch(oids):
    body = json.dumps({"operation": "download", "transfers": ["basic"],
                       "objects": [{"oid": o, "size": ptrs[o][0]} for o in oids]}).encode()
    r = urllib.request.urlopen(urllib.request.Request(API, data=body, headers=HDR), timeout=120)
    return json.load(r)["objects"]
def fetch(obj):
    oid, (size, paths) = obj["oid"], ptrs[obj["oid"]]
    act = obj["actions"]["download"]
    tmp = paths[0] + ".lfs_tmp"
    h = hashlib.sha256()
    with urllib.request.urlopen(urllib.request.Request(act["href"], headers=act.get("header", {})), timeout=600) as r, open(tmp, "wb") as out:
        for b in iter(lambda: r.read(1 << 20), b""):
            h.update(b); out.write(b)
    if h.hexdigest() != oid or os.path.getsize(tmp) != size:
        os.remove(tmp); return (oid, False)
    for p in paths[1:]:
        with open(tmp, "rb") as src, open(p + ".lfs_tmp", "wb") as dst:
            dst.write(src.read())
        os.replace(p + ".lfs_tmp", p)
    os.replace(tmp, paths[0])
    return (oid, True)
oids, objs = list(ptrs), []
for i in range(0, len(oids), 100):
    objs += batch(oids[i:i + 100])
bad = [o["oid"] for o in objs if "actions" not in o]
res = ThreadPool(8).map(fetch, [o for o in objs if "actions" in o])
bad += [oid for oid, ok in res if not ok]
print("GATE lfs_objects_verified", "PASS" if not bad and len(res) == len(ptrs) else "FAIL")
print("TOOL lfs fetched=%d failed=%d" % (len(res), len(bad)))
sys.exit(1 if bad else 0)

#!/usr/bin/env python3
"""s03_process_inventory: QGRAF inventory of every partonic process and cross-section term
alpha_s^a alpha_em^b (a <= 3, b <= 3, exchanged photon counted in b) for large-q_T SIDIS.

Process: e(l) + i -> e(l') + F, i in {q, qbar, g, A}, F = 2..5 final partons/photons.
Each amplitude is counted by QGRAF per (loops L, gs power k, ge power l, lepton class):
lepton class 'h' = exactly one photon vertex on the electron line (single-exchange,
hadron side), 'l' = two or more (lepton-side radiation, lepton-quark boxes).
Cross-section terms pair amplitudes with identical externals: a = (k1+k2)/2, b = (l1+l2)/2.

Usage: python3 s03_process_inventory.py <qgraf> <outdir> [max_final] [workers]
Outputs (outdir): amplitudes.json, terms.json, channels.json, checks.json, summary.md
"""
import itertools, json, os, subprocess, sys, tempfile
from collections import defaultdict
from multiprocessing import Pool

QGRAF, OUT = sys.argv[1], sys.argv[2]
MAXF = int(sys.argv[3]) if len(sys.argv) > 3 else 5
WORKERS = int(sys.argv[4]) if len(sys.argv) > 4 else 8
AMAX, BMAX = 3, 3                       # a <= 3, b <= 3 (R1)
PARTONS = ["q", "qbar", "Q", "Qbar", "g", "A"]
INITIAL = ["q", "qbar", "g", "A"]
FLAV = {"q": (1, 0), "qbar": (-1, 0), "Q": (0, 1), "Qbar": (0, -1), "g": (0, 0), "A": (0, 0)}

MODEL = """% QCD+QED, lepton e, quark flavours q and Q; coupling tags
[ integer v_functions :: gs, ge, lep ]
[ e, ebar, - ]
[ q, qbar, - ]
[ Q, Qbar, - ]
[ g, g, + ]
[ A, A, + ]
[ gh, ghbar, - ]
[ ebar, e, A ; gs= 0, ge= 1, lep= 1 ]
[ qbar, q, A ; gs= 0, ge= 1, lep= 0 ]
[ Qbar, Q, A ; gs= 0, ge= 1, lep= 0 ]
[ qbar, q, g ; gs= 1, ge= 0, lep= 0 ]
[ Qbar, Q, g ; gs= 1, ge= 0, lep= 0 ]
[ g, g, g ; gs= 1, ge= 0, lep= 0 ]
[ g, g, g, g ; gs= 2, ge= 0, lep= 0 ]
[ ghbar, gh, g ; gs= 1, ge= 0, lep= 0 ]
"""
STYLE = "<prologue>\n<diagram>\nD <diagram_index>\n<epilogue>\n<exit>\n"


def flavour(parts):
    return tuple(sum(FLAV[p][j] for p in parts) for j in (0, 1))


def processes():
    for i in INITIAL:
        for n in range(2, MAXF + 1):
            for F in itertools.combinations_with_replacement(PARTONS, n):
                if flavour(F) == flavour([i]):
                    yield i, F


def power(nfinal, L):
    # total coupling power of an amplitude with 3+nfinal external legs and L loops
    return (3 + nfinal) - 2 + 2 * L


def needed_runs():
    """Amplitude (process, L, k, l) that can pair with some partner inside a <= 3, b <= 3."""
    runs = []
    for i, F in processes():
        n = len(F)
        for L1 in range(0, 6):
            P1 = power(n, L1)
            for k1 in range(0, P1 + 1):
                l1 = P1 - k1
                if l1 < 2:
                    continue
                ok = False
                for L2 in range(0, L1 + 1):           # partner with L2 <= L1 (other half by symmetry)
                    P2 = power(n, L2)
                    for k2 in range(0, P2 + 1):
                        l2 = P2 - k2
                        if l2 >= 2 and (k1 + k2) % 2 == 0 and (l1 + l2) % 2 == 0 \
                                and (k1 + k2) // 2 <= AMAX and (l1 + l2) // 2 <= BMAX:
                            ok = True
                    if L2 < L1:
                        P2 = power(n, L1)  # also allow partner with L2 > L1 via symmetry below
                for L2 in range(L1 + 1, 6):
                    P2 = power(n, L2)
                    for k2 in range(0, P2 + 1):
                        l2 = P2 - k2
                        if l2 >= 2 and (k1 + k2) % 2 == 0 and (l1 + l2) % 2 == 0 \
                                and (k1 + k2) // 2 <= AMAX and (l1 + l2) // 2 <= BMAX:
                            ok = True
                if ok:
                    runs.append((i, F, L1, k1, l1))
    return runs


def count(run):
    i, F, L, k, l = run
    res = {}
    with tempfile.TemporaryDirectory(dir=os.environ.get("TMPDIR")) as d:
        open(os.path.join(d, "m.mod"), "w").write(MODEL)
        open(os.path.join(d, "c.sty"), "w").write(STYLE)
        for cls, (lo, hi) in (("h", (1, 1)), ("l", (2, 99))):
            dat = "\n".join([
                "output= 'out' ;", "style= 'c.sty' ;", "model= 'm.mod' ;",
                f"in= e, {i} ;", f"out= e, {', '.join(F)} ;", f"loops= {L} ;",
                "loop_momentum= l ;", "options= onshell, notadpole, nosnail ;",
                f"true= vsum[ gs, {k}, {k} ] ;", f"true= vsum[ ge, {l}, {l} ] ;",
                f"true= vsum[ lep, {lo}, {hi} ] ;", ""])
            open(os.path.join(d, "qgraf.dat"), "w").write(dat)
            p = subprocess.run([QGRAF], cwd=d, stdout=subprocess.PIPE, stderr=subprocess.PIPE, universal_newlines=True)
            outf = os.path.join(d, "out")
            if p.returncode != 0 or not os.path.exists(outf):
                raise RuntimeError(f"qgraf failed for {run} {cls}: {p.stdout[-400:]}")
            res[cls] = sum(1 for line in open(outf) if line.startswith("D "))
            os.remove(outf)
    return run, res


def channel(i, j):
    """Canonical channel name: conjugate an incoming antiquark, relabel flavours."""
    conj = {"q": "qbar", "qbar": "q", "Q": "Qbar", "Qbar": "Q", "g": "g", "A": "A"}
    if i == "qbar":
        i, j = "q", conj[j]
    if i in ("g", "A"):                       # no incoming flavour: tagged Q is just "q"
        j = {"Q": "q", "Qbar": "qbar"}.get(j, j)
        if j == "qbar":                       # C maps tagged antiquark to tagged quark
            j = "q"
    names = {("q", "q"): "Hqq", ("q", "qbar"): "Hqqbar", ("q", "Q"): "Hqqprime",
             ("q", "Qbar"): "Hqqbarprime", ("q", "g"): "Hqg", ("q", "A"): "HqA",
             ("g", "q"): "Hgq", ("g", "g"): "Hgg", ("g", "A"): "HgA",
             ("A", "q"): "HAq", ("A", "g"): "HAg", ("A", "A"): "HAA"}
    return names[(i, j)]


def main():
    os.makedirs(OUT, exist_ok=True)
    runs = needed_runs()
    print(f"PROGRESS 0/{len(runs)} qgraf amplitude counts", flush=True)
    amps = {}
    with Pool(WORKERS) as pool:
        for n, (run, res) in enumerate(pool.imap_unordered(count, runs, chunksize=4), 1):
            amps[run] = res
            if n % 200 == 0:
                print(f"PROGRESS {n}/{len(runs)}", flush=True)
    # keep only non-empty amplitudes
    amp_list = [dict(initial=r[0], final=list(r[1]), loops=r[2], gs=r[3], ge=r[4], **c)
                for r, c in sorted(amps.items()) if c["h"] or c["l"]]
    json.dump(amp_list, open(os.path.join(OUT, "amplitudes.json"), "w"), indent=1)

    byproc = defaultdict(list)
    for a in amp_list:
        byproc[(a["initial"], tuple(a["final"]))].append(a)
    terms = []
    for (i, F), lst in byproc.items():
        for A1, A2 in itertools.combinations_with_replacement(lst, 2):
            k, l = A1["gs"] + A2["gs"], A1["ge"] + A2["ge"]
            if k % 2 or l % 2 or k // 2 > AMAX or l // 2 > BMAX:
                continue
            for c1, c2 in itertools.product("hl", "hl"):
                if A1 is A2 and c1 > c2:
                    continue
                if A1[c1] and A2[c2]:
                    side = "hadron" if c1 == c2 == "h" else "lepton"
                    terms.append(dict(a=k // 2, b=l // 2, initial=i, final=list(F),
                                      loops=sorted([A1["loops"], A2["loops"]], reverse=True),
                                      side=side, ndiag=[A1[c1], A2[c2]],
                                      channels=sorted({channel(i, j) for j in set(F)})))
    json.dump(terms, open(os.path.join(OUT, "terms.json"), "w"), indent=1)

    chan = defaultdict(lambda: defaultdict(set))
    for t in terms:
        for c in t["channels"]:
            nreal = len(t["final"]) - 1
            kind = "R" * (nreal - 1) + "V" * sum(t["loops"]) or "B"
            chan[c][f"({t['a']},{t['b']})"].add(f"{t['side']}:{kind}")
    chan_out = {c: {ab: sorted(v) for ab, v in d.items()} for c, d in sorted(chan.items())}
    json.dump(chan_out, open(os.path.join(OUT, "channels.json"), "w"), indent=1)

    # gate: hadron-side (1,2),(2,2) channels with incoming q/g and tagged partons = reference set
    ref = {"Hqq", "Hqg", "Hgq", "Hgg", "Hqqbar", "Hqqprime"}
    low = {c for t in terms if t["side"] == "hadron" and (t["a"], t["b"]) in ((1, 2), (2, 2))
           and t["initial"] in ("q", "qbar", "g") for c in t["channels"]
           if not c.endswith("A")}
    checks = dict(
        reference_channels_found=sorted(ref & low),
        reference_channels_missing=sorted(ref - low),
        extra_low_order_channels=sorted(low - ref),
        gate_reference_subset=ref <= low,
        n_qgraf_runs=len(runs), n_amplitudes=len(amp_list), n_terms=len(terms))
    json.dump(checks, open(os.path.join(OUT, "checks.json"), "w"), indent=1)

    with open(os.path.join(OUT, "summary.md"), "w") as f:
        f.write("# s03 inventory summary\n\n| (a,b) | side | terms | channels |\n|---|---|---|---|\n")
        agg = defaultdict(lambda: [0, set()])
        for t in terms:
            key = (t["a"], t["b"], t["side"])
            agg[key][0] += 1
            agg[key][1].update(t["channels"])
        for (a, b, s), (n, cs) in sorted(agg.items()):
            f.write(f"| ({a},{b}) | {s} | {n} | {', '.join(sorted(cs))} |\n")
    print("GATE reference_channels", "PASS" if checks["gate_reference_subset"] else "FAIL")
    print("TOOL", json.dumps({k: v for k, v in checks.items() if not k.startswith("n_")}))
    print("DONE")


if __name__ == "__main__":
    main()

# x107c_regions (2026-12-08, notes item 190) = x107b_regions with every distinct facet per eps-part: 'REGC fam i ep:ip1/ip2/...' (one ip per facet).
# x107b_regions = x107_regions with paths: usage python -I x107b_regions.py <ncpu> <masters file> <regions file>.
# x107_regions (2026-12-06, items 165, 167(h)): eps-parts of the threshold regions of the sector of EVERY master of the eps-form
# subsystems (x96b's eps_parts on the lines of the sector; dots and numerators do not change the polytope).  Input
# allch_e_local/masters_S.txt (x107_masters.wls), families.m + families2.m.  Output allch_e_local/regions_S.txt: "REG fam i parts".
# v2: also the integer part of every region exponent, with the dots of the master (nu_i = a_i); masters with numerators get
#     "NUM" (their integer parts are not bounded by the polytope).  Line: "REG fam i ep:ip,ep:ip,..." (minimal ip per eps-part).
# usage: python -I x107_regions.py [ncpu]
import sys, re
from multiprocessing import Pool
import importlib.util
spec = importlib.util.spec_from_file_location('x96b', 'x96b_batch.py')
src = open('x96b_batch.py').read().split('def work(item):')[0]       # only the definitions (families, eps_parts)
ns = {}; exec(compile(src, 'x96b_batch.py', 'exec'), ns)
fams = {}
for fn in ['allch_e_local/families.m', 'allch_e_local/families2.m']:
    fams.update(ns['families'](fn))
rows = [l.split() for l in open(sys.argv[2]) if l.strip()]
import numpy as np, sympy as sp
from scipy.spatial import ConvexHull
s23 = sp.Symbol('s23'); GRAM = ns['GRAM']
def regions(lines, nu):
    N = len(lines); x = sp.symbols('x1:%d' % (N + 1))
    A = sp.zeros(2, 2); Bv = [sp.zeros(3, 1), sp.zeros(3, 1)]; C = 0
    for xi, ((a, b), c) in zip(x, lines):
        ab = [a, b]; cv = sp.Matrix(c)
        for j in range(2):
            for k in range(2): A[j, k] += xi * ab[j] * ab[k]
            Bv[j] += xi * ab[j] * cv
        C += xi * (cv.T * GRAM * cv)[0, 0]
    U = sp.expand(A.det()); adj = A.adjugate()
    F = sp.expand(-(U * C - sum(adj[j, k] * (Bv[j].T * GRAM * Bv[k])[0, 0] for j in range(2) for k in range(2))))
    if U == 0 or F == 0: return None
    pU = np.array([m for m, c in sp.Poly(U, *x, s23).terms() if c != 0], dtype=float)
    pF = np.array([m for m, c in sp.Poly(F, *x, s23).terms() if c != 0], dtype=float)
    pts = np.array(sorted({tuple(u + f) for u in pU for f in pF}), dtype=float)
    D = pts - pts[0]; _, sv, Vt = np.linalg.svd(D, full_matrices=True); rk = int((sv > 1e-9).sum())
    rs = []; W = [w for w in Vt[rk:] if abs(w[-1]) > 1e-9]
    if W: w = W[0] / W[0][-1]; rs.append(w[:-1])
    else:
        hull = ConvexHull(D @ Vt[:rk].T)
        for eq in hull.equations:
            n_in = -(eq[:-1] @ Vt[:rk])
            if n_in[-1] > 1e-9: rs.append(n_in[:-1] / n_in[-1])
    nu = np.array(nu, dtype=float); nut = nu.sum(); out = {}
    for r in rs:
        r = r - r.min()
        hU = (pU[:, :-1] @ r + pU[:, -1]).min(); hF = (pF[:, :-1] @ r + pF[:, -1]).min()
        ep = round(3 * hU - 2 * hF, 6); ip = round(float(r @ nu) + hU * (nut - 6) - hF * (nut - 4), 6)
        key = tuple(np.round(r, 6))
        out.setdefault(ep, {})[key] = ip
    return sorted((ep, sorted(d.values())) for ep, d in out.items())
secs = sorted({(f, ix) for f, _, ix in rows})
def job(fs):
    f, ix = fs; a = list(map(int, ix.split(','))); sec = [i + 1 for i, v in enumerate(a) if v > 0]
    try: return fs, (regions([fams[f][i - 1] for i in sec], [a[i - 1] for i in sec]), any(v < 0 for v in a))
    except Exception as ex: return fs, 'ERR ' + str(ex)[:60]
if __name__ == '__main__':
    with Pool(int(sys.argv[1]) if len(sys.argv) > 1 else 8) as p: res = dict(p.map(job, secs))
    with open(sys.argv[3], 'w') as out:
        for f, i, ix in rows:
            r = res[(f, ix)]
            if isinstance(r, str) or r[0] is None: out.write('REGC %s %s %s\n' % (f, i, 'NA' if not isinstance(r, str) else r.replace(' ', '_'))); continue
            out.write('REGC %s %s %s%s\n' % (f, i, ','.join('%g:%s' % (ep, '/'.join('%g' % q for q in ips)) for ep, ips in r[0]), ' NUM' if r[1] else ''))
    print(len(secs), 'masters (distinct);', sum(1 for v in res.values() if isinstance(v, str)), 'errors')

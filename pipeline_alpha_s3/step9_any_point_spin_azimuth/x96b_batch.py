# x96b_batch (2026-12-06, item 166): the region test of x96 for every exponent block of every family (EXP lines of
# allch_e/export_step3_sl.txt, written by x95b on the cluster).  A block is populated iff one of its sectors has a region other
# than the hard one (x_i ~ s23^0); such regions carry s23^{(int) + h eps}, h != 0 (U*F polytope, Pak--Smirnov).
# Output: one line per block "fam block populated(0/1) eps-parts"; plus per family the populated block list (input of x97).
# usage: python -I x96b_batch.py export_step3_sl.txt families.m out.txt [ncpu]
import sys, re, json
from multiprocessing import Pool
import numpy as np, sympy as sp
from scipy.spatial import ConvexHull

def families(path):
    txt = open(path).read().replace('\n', ' ')
    return {m.group(1): eval(m.group(2).replace('{', '[').replace('}', ']'))
            for m in re.finditer(r'"(\w+)"\s*->\s*(\{(?:[^"])*?\}\}\})', txt)}

S, T = sp.Integer(3), sp.Rational(-1, 2)          # slice point, Q2 = 1
Q2 = sp.Integer(1); s23 = sp.Symbol('s23')
GRAM = sp.Matrix([[0, (Q2 + S) / 2, (Q2 + S - s23 + T) / 2], [(Q2 + S) / 2, -Q2, -(Q2 + T) / 2], [(Q2 + S - s23 + T) / 2, -(Q2 + T) / 2, 0]])

def eps_parts(lines):
    """eps-parts 3 h_U - 2 h_F of all regions of the sector with these lines (x96 logic)."""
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
    rs = []
    W = [w for w in Vt[rk:] if abs(w[-1]) > 1e-9]
    if W:
        w = W[0] / W[0][-1]; rs.append(w[:-1])
    else:
        hull = ConvexHull(D @ Vt[:rk].T)
        for eq in hull.equations:
            n_in = -(eq[:-1] @ Vt[:rk])
            if n_in[-1] > 1e-9: rs.append(n_in[:-1] / n_in[-1])
    out = set()
    for r in rs:
        r = r - r.min()
        hU = (pU[:, :-1] @ r + pU[:, -1]).min(); hF = (pF[:, :-1] @ r + pF[:, -1]).min()
        out.add(round(3 * hU - 2 * hF, 6))
    return sorted(out)

def work(item):
    fam, blk, secs, lines_of = item
    parts = set(); err = None
    for sec in secs:
        try:
            e = eps_parts([lines_of[i - 1] for i in sec])
            if e: parts |= set(e)
        except Exception as ex:      # report, never guess
            err = repr(ex)
    pop = any(abs(h) > 1e-9 for h in parts)
    return fam, blk, pop, sorted(parts), err

if __name__ == '__main__':
    exp_file, fam_file, out_file = sys.argv[1:4]; ncpu = int(sys.argv[4]) if len(sys.argv) > 4 else 8
    fams = families(fam_file)
    items = []
    for ln in open(exp_file):
        if not ln.startswith('EXP '): continue
        _, fam, blk, secs, _ = ln.split()
        items.append((fam, int(blk), [[int(i) for i in s.split(',')] for s in secs.split(';')], fams[fam]))
    with Pool(ncpu) as p: res = p.map(work, items, chunksize=1)
    with open(out_file, 'w') as f:
        for fam, blk, pop, parts, err in res:
            f.write(f'BLK {fam} {blk} {int(pop)} {",".join(str(h) for h in parts)}' + (f' ERR {err}' if err else '') + '\n')
        byf = {}
        for fam, blk, pop, parts, err in res:
            if pop: byf.setdefault(fam, []).append(blk)
        for fam in sorted({r[0] for r in res}):
            f.write(f'POP {fam} {",".join(str(b) for b in sorted(byf.get(fam, [])))}\n')
    print(f'{len(res)} exponent blocks, {sum(r[2] for r in res)} populated, {sum(1 for r in res if r[4])} errors')

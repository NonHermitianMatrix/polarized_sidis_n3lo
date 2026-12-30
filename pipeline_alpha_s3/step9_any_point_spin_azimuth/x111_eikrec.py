# x111_eikrec (2026-12-06, notes item 171): recipes of the eikonal threshold regions (lambda = -3, -4) of the masters.
# A region = three-particle cut (k1+k2+k3 = X) + soft subset S of the cut momenta (soft: all components ~ s23; the others
# collinear to X, virtuality ~ s23).  Only (cut, S) whose line weights are a facet of the Lee-Pomeransky polytope (x107) are kept
# (the others are scaleless).  Canonical leading forms of the other lines (the collinear momentum k_c eliminated):
#   quad (P'=0), eik (P' lightlike, not ~X): E = -2 v.l, Xline (P' = g X): E = -g^2 s - 2 g X.(tau.l), hard: E = -P'^2, tree(z).
# Types:  S1  (|S| = 1): soft J (one quadratic, eikonals, Delta-line) x collinear bubble with trees in z.
#         N1  (|S| = 2): l_a, l_b soft, K = l_a + l_b; inner bubble (l_a^2, l_b^2) with <= 1 eikonal on l_a or l_b; outer J in K.
# Output allch_e_local/eik_recipes.txt, one line per (fam, m, lam): "EIK fam m lam k type <Mathematica association>" or "EIKNO fam m lam reason".
# usage: python -I x111_eikrec.py F10 F9 ...
import sys, os, itertools
from fractions import Fraction as Fr
import numpy as np
fams_want = sys.argv[1:]; sys.argv = ['x']
src = open('x107_regions.py').read().split("if __name__ == '__main__':")[0]
src = src.replace("    nu = np.array(nu, dtype=float); nut = nu.sum(); out = {}", "    nu = np.array(nu, dtype=float); nut = nu.sum(); out = {}; allf = []")
src = src.replace("        out[ep] = min(ip, out.get(ep, 1e9))", "        out[ep] = min(ip, out.get(ep, 1e9)); allf.append((ep, ip, tuple(round(v, 4) for v in r)))")
src = src.replace("    return sorted(out.items())", "    return sorted(out.items()), allf")
ns = {'__name__': 'x111'}; exec(compile(src, 'x107_regions.py', 'exec'), ns)
fams = ns['fams']; rows = ns['rows']
G = [[0, 2, Fr(7, 4)], [2, -1, Fr(-1, 4)], [Fr(7, 4), Fr(-1, 4), 0]]; Xm = [1, 1, -1]
dot = lambda a, b: sum(a[i] * G[i][j] * b[j] for i in range(3) for j in range(3))
mstr = lambda v: '{' + ','.join(str(x).replace('/', '/') for x in v) + '}'
def isX(P):
    for g in [Fr(1), Fr(-1), Fr(2), Fr(-2)]:
        if all(P[m] == g * Xm[m] for m in range(3)): return g
    return None
def regions_of(F, idx):
    L = fams[F]; pos = [i for i in range(9) if idx[i] > 0]; allp = [i for i in range(9) if idx[i] != 0]
    mins, allf = ns['regions']([L[i] for i in pos], [idx[i] for i in pos])
    facets = {(round(ep), round(ip), tuple(round(x, 4) for x in r)) for ep, ip, r in allf if ep <= -3}
    cuts = []
    for t in itertools.combinations(pos, 3):
        for sg in itertools.product([1, -1], repeat=3):
            if all(sum(sg[j] * L[t[j]][0][a] for j in range(3)) == 0 for a in range(2)) and \
               [sum(-sg[j] * L[t[j]][1][a] for j in range(3)) for a in range(3)] == Xm and L[t[0]][0] != [0, 0]:
                cuts.append((t, sg)); break
    out = []
    for t, sg in cuts:
        M = np.array([[L[t[0]][0][a] * sg[0], L[t[1]][0][a] * sg[1]] for a in range(2)], dtype=float)
        P0 = [[sg[j] * (-L[t[j]][1][a]) for a in range(3)] for j in range(3)]
        def rep(i):
            mu = np.linalg.solve(M, np.array(L[i][0], dtype=float)); mu = [Fr(round(x * 2), 2) for x in mu]
            return [mu[0], mu[1], Fr(0)], [-L[i][1][a] - mu[0] * P0[0][a] - mu[1] * P0[1][a] for a in range(3)]
        for S in [(0,), (1,), (2,), (0, 1), (0, 2), (1, 2)]:
            col = [j for j in range(3) if j not in S]; c0 = col[0]
            w = {}; forms = {}; bad = None
            for i in allp:
                if i in t:
                    j = t.index(i); w[i] = 2 if j in S else 1; forms[i] = ('cut', j); continue
                s, P = rep(i)
                if s[c0] != 0:
                    a = s[c0]; s = [s[j] - a for j in range(3)]; s[c0] = 0; P = [P[m] + a * Xm[m] for m in range(3)]
                colc = [s[j] for j in col[1:]]; tau = [s[j] for j in S]; g = isX(P); P2 = dot(P, P)
                if any(c != 0 for c in colc):
                    if g is not None or P == [0, 0, 0]: bad = 'line %d couples soft and collinear' % (i + 1); w[i] = 1; forms[i] = ('coupled',)
                    else: w[i] = 0; forms[i] = ('tree', colc[0], P)
                elif P == [0, 0, 0]: w[i] = 2; forms[i] = ('quad', tau)
                elif g is not None: w[i] = 1; forms[i] = ('xline', g, tau)
                elif P2 == 0: w[i] = 1; forms[i] = ('eik', P, tau)
                else: w[i] = 0; forms[i] = ('hard', P2)
            ep = -3 if len(S) == 1 else -4; ip = (6 if len(S) == 1 else 8) - sum(idx[i] * w[i] for i in allp)
            wv = [w[i] for i in pos]; r = tuple(round(float(max(wv) - x), 4) for x in wv)
            if (ep, ip, r) in facets: out.append((ep, ip, r, t, sg, S, forms, bad))
    return facets, out
def recipe(F, idx, reg):
    ep, ip, r, t, sg, S, forms, bad = reg
    if bad: return None, bad
    sgn = (-1) ** sum(idx)
    hard = [(f[1], idx[i]) for i, f in forms.items() if f[0] == 'hard']
    if len(S) == 1:
        s = S[0]; col = [j for j in range(3) if j != s]
        a_s = idx[t[s]]; a_a = idx[t[col[0]]]; a_b = idx[t[col[1]]]
        # canonical forms eliminated k_{col[0]}: trees are linear in the fraction of k_{col[1]} (coefficient colc); z := fraction of col[1]
        trees = []; eiks = []; xl = []
        for i, f in forms.items():
            if f[0] == 'tree':   # Q = c z X + P', E = -(P'^2 + 2 c z X.P')
                c, P = f[1], f[2]; trees.append((-dot(P, P), -2 * c * dot(Xm, P), idx[i]))
            elif f[0] == 'eik':  # mom = tau l + P': E = -2 tau P'.l -> v = tau P'
                eiks.append(([f[2][0] * x for x in f[1]], idx[i]))
            elif f[0] == 'xline':  # E = -g^2 s - 2 g tau X.l ; Delta-line v = g tau X
                xl.append((f[1], f[2][0], idx[i]))
            elif f[0] == 'quad':
                return None, 'second soft quadratic'
        # bubble: P = X - l (l = k_s): E = -s + 2 X.l -> v = -X, power a_a + a_b - d/2
        xpow = []
        for g, ta, a in xl:
            if g * ta == -1 and g * g == 1: xpow.append(a)
            else: return None, 'X-line with other direction/mass'
        dirs = {}
        for v, a in eiks:
            key = None
            for k0 in dirs:
                rat = [Fr(v[m], k0[m]) for m in range(3) if k0[m] != 0]
                if all(v[m] * k0[m] != 0 or v[m] == k0[m] == 0 for m in range(3)) and len(set(rat)) == 1 and rat[0] > 0: key = k0; fac = rat[0]
            if key is None: dirs[tuple(v)] = [(1, a)]
            else: dirs[key].append((fac, a))
        if len(dirs) != 2: return None, '%d eikonal directions' % len(dirs)
        dl = list(dirs.items())
        rec = '<|"type"->"S1","lam"->-3,"k"->%d,"sign"->%d,"hard"->{%s},"col"->{%d,%d,{%s}},"a0"->%d,"eik"->{%s},"xpow"->%d|>' % (
            ip, sgn, ','.join('{%s,%d}' % (str(-P2), a) for P2, a in hard), a_b, a_a,
            ','.join('{%s,%s,%d}' % (e0, e1, a) for e0, e1, a in trees), a_s,
            ','.join('{%s,{%s}}' % (mstr(v), ','.join('{%s,%d}' % (fc, a) for fc, a in lst)) for v, lst in dl), sum(xpow))
        # col: {a of the line whose fraction is z (col[1]), a of the other}
        return rec, None
    else:
        sa, sb = S; c = [j for j in range(3) if j not in S][0]
        a_c = idx[t[c]]
        quads = [(f[1], idx[i]) for i, f in forms.items() if f[0] == 'quad']
        if quads: return None, 'extra soft quadratic'
        eiks = [(f[1], f[2], idx[i]) for i, f in forms.items() if f[0] == 'eik']
        xl = [(f[1], f[2], idx[i]) for i, f in forms.items() if f[0] == 'xline']
        # N1: K = l_a + l_b; lines on K: tau = (u,u); inner eikonal on l_a alone (tau = (u,0)) or l_b alone (0,u)
        onK = [e for e in eiks if e[1][0] == e[1][1]]; inn = [e for e in eiks if e[1][0] != e[1][1]]
        if any(e[1][0] != 0 and e[1][1] != 0 for e in inn): return None, 'eikonal on l_a - l_b'
        if len(inn) > 1: return None, '%d inner eikonals' % len(inn)
        for g, ta, a in xl:
            if not (ta[0] == ta[1] and g * ta[0] == -1 and g * g == 1): return None, 'X-line not on K'
        xpow = a_c + sum(a for g, ta, a in xl)
        # inner: line "x" carries the eikonal (its momentum l_x = u^-1 ... ) ; tau sign u: mom = u l_x + P' -> E = -2 u P'.l_x
        a_a = idx[t[sa]]; a_b = idx[t[sb]]
        if inn:
            P, tau, a_in = inn[0]; u = tau[0] if tau[0] != 0 else tau[1]; vin = [u * x for x in P]
            ax, ay = (a_a, a_b) if tau[0] != 0 else (a_b, a_a)
        else: vin = [0, 0, 0]; a_in = 0; ax, ay = a_a, a_b
        outs = [([e[1][0] * x for x in e[0]], e[2]) for e in onK]
        rec = '<|"type"->"N1","lam"->-4,"k"->%d,"sign"->%d,"hard"->{%s},"inner"->{%d,%d,%s,%d},"eik"->{%s},"xpow"->%d|>' % (
            ip, sgn, ','.join('{%s,%d}' % (str(-P2), a) for P2, a in hard), ax, ay, mstr(vin), a_in,
            ','.join('{%s,%d}' % (mstr(v), a) for v, a in outs), xpow)
        return rec, None
if __name__ == '__main__':
    regS = {}
    for l in open('allch_e_local/regions_S.txt'):
        p = l.split()
        if p[0] == 'REG' and p[1] in fams_want and p[3] != 'NA': regS[(p[1], p[2])] = ({round(float(a.split(':')[0])): round(float(a.split(':')[1])) for a in p[3].split(',')}, len(p) > 4)
    with open('allch_e_local/eik_recipes_%s.txt' % '_'.join(fams_want), 'w') as fo:
        for f, i, ix in rows:
            if f not in fams_want or (f, i) not in regS: continue
            cen, num = regS[(f, i)]
            if not any(l <= -3 for l in cen): continue
            idx = list(map(int, ix.split(',')))
            facets, regs = regions_of(f, idx)
            for lam in [l for l in cen if l <= -3]:
                kmin = cen[lam]; fs = [x for x in facets if x[0] == lam and x[1] == kmin]
                rs = [rg for rg in regs if rg[0] == lam and rg[1] == kmin]
                if len({rg[2] for rg in rs}) < len({x[2] for x in fs}): fo.write('EIKNO %s %s %d facet without a cut region\n' % (f, i, lam)); continue
                recs = [recipe(f, idx, rg) for rg in rs]
                if any(rc is None for rc, why in recs): fo.write('EIKNO %s %s %d %s\n' % (f, i, lam, '; '.join(why for rc, why in recs if rc is None))); continue
                fo.write('EIK %s %s %s %d %d {%s}\n' % (f, i, ix, lam, kmin, ','.join(rc for rc, why in recs)))
    print(open('allch_e_local/eik_recipes_%s.txt' % '_'.join(fams_want)).read())

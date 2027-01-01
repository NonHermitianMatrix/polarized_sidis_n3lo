# x111i_eikrec (2026-12-14, notes item 241) = x111h + lambda = -4 type N5 (soft kite with side content): soft u, K (both quadratic, unit),
#   w = K - u (no quadratic) with one Delta-line and two eikonals; N5a: two eikonals on u, none on K, those on w = - those on u;
#   N5b: one eikonal on u, one on K, those on w = {-(u one), +(K one)}.  Unit indices on all soft lines; hard lines any power.
#   Invariants (x207_eikspec4.m): N5a P = 2 v1.v2, Bk = -2 v1.v3, Bp = -2 v2.v3; N5b P = -2 va.vb, Bk = -2 va.v3, Bp = 2 vb.v3.
#   Output allch_e_local/eiki_<fams>.txt.
# x111h_eikrec (2026-12-08, notes item 200) = x111g + lambda = -4 type N4 (soft kite): soft momenta l1, l2, K = l1 + l2; quadratic on K
#   (index 1) and on l1, l2 (indices aq in {(1,1), (0,1), (1,0)}); one eikonal and one Delta-line (unit) on each of l1, l2 alone, nothing
#   linear on K; Delta directions opposite (v5 = -v4).  Invariants A = 2 v1.v4, B = 2 v5.v6, C = -2 v1.v6 (x166_eikspec3.m).
#   Output allch_e_local/eikh_<fams>.txt.
# x111g_eikrec (2026-12-08) = x111e_eikrec on all disc-subsystem masters (masters_g.txt, regions_g.txt; output eikg_<fams>.txt), for x110g.
# x111d_eikrec = x111c + lambda = -4 type N2 (notes item 175): three soft quadratics m1, m2, m3 = q1 m1 + q2 m2 (a two-loop theta),
#   one linear direction on each: Delta-lines on one momentum (u), eikonals on the other two (w, n), oriented so that n = u + w.
#   Closed form (Schwinger; pairs weighted by the alpha of the opposite line): x111_eikspec2.m.  Positive powers only.
# x111c_eikrec = x111b + lambda = -2 soft x hard (type S0, notes item 173): soft loop l = mom(s) (quad / eik / Delta-lines / constants),
#   the other loop hard: its lines at leading power (l dropped) must form a bubble with Q^2 != 0 (Gamma functions); emitted only if every
#   facet at the census minimum is of this type (no overlap with the collinear class -2 rows).
# x111b_eikrec (2026-12-07, notes item 171): recipes of the eikonal threshold regions (lambda = -3, -4), general routing.
# lambda = -3: one soft loop momentum l = mom(s) (line s quadratic, ~s23^2) and a bubble (b1, b2) collinear to a lightlike n in {X, k, p}
#   with momentum P_b = n - rho l (virtuality ~ s23): b1 = m ~ z n, b2 = beta (m - n) + alpha l, rho = alpha/beta.
#   n = X: bubble -> Delta-line (-s + 2 rho X.l)^(d/2-a_b1-a_b2);  n = k, p: bubble -> eikonal (2 rho n.l)^(d/2-a_b1-a_b2).
#   Other lines: beta != 0 -> tree in z, E = -(P'^2 + 2 beta z n.P'); beta = 0 -> soft forms (eik, Delta-line P' = +-X, hard).
# lambda = -4: two soft loop momenta l1 = mom(i), l2 = mom(j); all other lines quad / eik / Delta / hard.  Type N1: K = s1 l1 + s2 l2,
#   inner bubble (l_x = s1 l1, l_y = s2 l2) with <= 1 eikonal on l_x alone; all other lines on K (quadratic K^2 allowed).
# Type N3: no third quadratic, eikonals on l1 alone, eikonals/Delta-lines on l2 alone, Delta-lines on l1+l2 couple (iterated J).
# Only candidates whose line weights are a facet of the LP polytope (x107) are kept; the others are scaleless or not regions.
# Output allch_e_local/eikb_<fams>.txt: "EIK fam m ix lam k {recipes}" or "EIKNO fam m lam reason".  usage: python -I x111b_eikrec.py F36 F14 ...
import sys, itertools
from fractions import Fraction as Fr
fams_want = sys.argv[1:]; sys.argv = ['x', '1', 'allch_e_local/masters_g.txt', 'allch_e_local/regions_g.txt']
src = open('x107b_regions.py').read().split("if __name__ == '__main__':")[0]
src = src.replace("    nu = np.array(nu, dtype=float); nut = nu.sum(); out = {}", "    nu = np.array(nu, dtype=float); nut = nu.sum(); out = {}; allf = []")
src = src.replace("        out[ep] = min(ip, out.get(ep, 1e9))", "        out[ep] = min(ip, out.get(ep, 1e9)); allf.append((ep, ip, tuple(round(v, 4) for v in r)))")
src = src.replace("    return sorted(out.items())", "    return sorted(out.items()), allf")
ns = {'__name__': 'x111b'}; exec(compile(src, 'x107b_regions.py', 'exec'), ns)
fams = ns['fams']; rows = ns['rows']
G = [[0, 2, Fr(7, 4)], [2, -1, Fr(-1, 4)], [Fr(7, 4), Fr(-1, 4), 0]]; Xm = [Fr(1), Fr(1), Fr(-1)]
dot = lambda a, b: sum(a[i] * G[i][j] * b[j] for i in range(3) for j in range(3))
ms = lambda v: '{' + ','.join(str(x) for x in v) + '}'
def xg(P):
    for g in [Fr(1), Fr(-1)]:
        if all(P[m] == g * Xm[m] for m in range(3)): return g
    return None
def decomp(L, i, base):   # mom_i = c1 base1 + c2 base2 + P'  (base = two line indices with independent loop parts)
    (a1, b1), (a2, b2) = L[base[0]][0], L[base[1]][0]; det = a1 * b2 - a2 * b1
    a, b = L[i][0]; c1 = Fr(a * b2 - a2 * b, det); c2 = Fr(a1 * b - a * b1, det)
    P = [Fr(-L[i][1][m]) - c1 * Fr(-L[base[0]][1][m]) - c2 * Fr(-L[base[1]][1][m]) for m in range(3)]
    return c1, c2, P
def soft_form(P, a):   # line with momentum t + P', t a soft combination
    if P == [0, 0, 0]: return ('quad',)
    g = xg(P)
    if g is not None: return ('dl', g)
    if dot(P, P) == 0: return ('eik', P)
    return ('hard', dot(P, P))
def cands(F, idx):
    L = fams[F]; pos = [i for i in range(9) if idx[i] > 0]; allp = [i for i in range(9) if idx[i] != 0]
    mins, allf = ns['regions']([L[i] for i in pos], [idx[i] for i in pos])
    facets = {(round(ep), round(ip), tuple(round(x, 4) for x in r)) for ep, ip, r in allf if ep <= -2}
    out = []
    indep = lambda i, j: L[i][0][0] * L[j][0][1] - L[j][0][0] * L[i][0][1] != 0
    # lambda = -3
    for s in pos:
        for b1 in pos:
            if b1 == s or not indep(s, b1): continue
            dec = {i: decomp(L, i, (s, b1)) for i in allp}
            for b2 in pos:
                if b2 in (s, b1): continue
                al, be, P = dec[b2]
                if be == 0: continue
                n = [-x / be for x in P]
                if n == [0, 0, 0] or dot(n, n) != 0 or al == 0: continue
                w = {s: 2, b1: 1, b2: 1}; forms = {}; bad = None
                for i in allp:
                    if i in (s, b1, b2): continue
                    a_, b_, P_ = dec[i]
                    if b_ != 0:
                        if dot(P_, P_) == 0 and dot(n, P_) == 0: bad = 'line %d coupled' % (i + 1)
                        forms[i] = ('tree', b_, P_); w[i] = 0
                    else:
                        f = soft_form(P_, a_); forms[i] = (f, a_)
                        w[i] = {'quad': 2, 'dl': 1, 'eik': 1, 'hard': 0}[f[0]]
                ip = 6 - sum(idx[i] * w[i] for i in allp); wv = [w[i] for i in pos]
                r = tuple(round(float(max(wv) - x), 4) for x in wv)
                if (-3, ip, r) in facets: out.append((-3, ip, r, ('S1g', s, b1, b2, al / be, n, forms, bad)))
    # lambda = -4
    for i1, i2 in itertools.combinations(pos, 2):
        if not indep(i1, i2): continue
        w = {i1: 2, i2: 2}; forms = {}
        for i in allp:
            if i in (i1, i2): continue
            t1, t2, P_ = decomp(L, i, (i1, i2)); f = soft_form(P_, None); forms[i] = (f, (t1, t2))
            w[i] = {'quad': 2, 'dl': 1, 'eik': 1, 'hard': 0}[f[0]]
        ip = 8 - sum(idx[i] * w[i] for i in allp); wv = [w[i] for i in pos]
        r = tuple(round(float(max(wv) - x), 4) for x in wv)
        if (-4, ip, r) in facets: out.append((-4, ip, r, ('N', i1, i2, forms)))
    # lambda = -2, soft x hard (S0): soft line s, hard loop represented by line h (independent loop part)
    for s_ in pos:
        for h in allp:
            if h == s_ or not indep(s_, h): continue
            w = {s_: 2}; forms = {}; hl = []
            for i in allp:
                if i == s_: continue
                c1, c2, P_ = decomp(L, i, (s_, h))
                if c2 != 0: hl.append((i, c2, P_)); w[i] = 0
                else:
                    f = soft_form(P_, c1); forms[i] = (f, c1); w[i] = {'quad': 2, 'dl': 1, 'eik': 1, 'hard': 0}[f[0]]
            ip = 4 - sum(idx[i] * w[i] for i in allp); wv = [w[i] for i in pos]
            r = tuple(round(float(max(wv) - x), 4) for x in wv)
            if (-2, ip, r) in facets: out.append((-2, ip, r, ('S0', s_, forms, hl)))
    return facets, out
def recipe(F, idx, c):
    sgn = (-1) ** sum(idx); L = fams[F]
    if c[0] == 'S1g':
        _, s, b1, b2, rho, n, forms, bad = c
        if bad: return None, bad
        hard, trees, eiks, dls = [], [], [], []
        for i, (f, a_) in [(i, v) for i, v in forms.items() if v[0] != 'tree']:
            if f[0] == 'hard': hard.append((-f[1], idx[i]))
            elif f[0] == 'eik': eiks.append(([a_ * x for x in f[1]], str(idx[i])))
            elif f[0] == 'dl': dls.append(([a_ * f[1] * x for x in Xm], idx[i]))   # E = -s - 2 a g X.l -> v3 = a g X
            else: return None, 'second soft quadratic'
        for i, v in forms.items():
            if v[0] == 'tree': trees.append((-dot(v[2], v[2]), -2 * v[1] * dot(n, v[2]), idx[i]))
        bpow = '%d - (2 - eps)' % (idx[b1] + idx[b2])
        if xg(n) is not None:   # bubble along X: P_b = n - rho l, E = -s + 2 rho n.l -> v3 = -rho n
            dls.append(([-rho * x for x in n], bpow))
        else: eiks.append(([-rho * x for x in n], bpow))
        v3s = {tuple(v) for v, a in dls}
        if len(v3s) != 1: return None, '%d Delta-line directions' % len(v3s)
        rec = '<|"type"->"S1g","sign"->%d,"hard"->{%s},"col"->{%d,%d,{%s}},"a0"->%d,"eik"->{%s},"v3"->%s,"b"->%s|>' % (
            sgn, ','.join('{%s,%d}' % (e, a) for e, a in hard), idx[b1], idx[b2], ','.join('{%s,%s,%d}' % t for t in trees), idx[s],
            ','.join('{%s,%s}' % (ms(v), a) for v, a in eiks), ms(list(v3s)[0]), ' + '.join('(%s)' % a for v, a in dls))
        return rec, None
    if c[0] == 'S0':
        _, s_, forms, hl = c
        hard, eiks, dls = [], [], []
        for i, (f, a_) in forms.items():
            if f[0] == 'hard': hard.append((-f[1], idx[i]))
            elif f[0] == 'eik': eiks.append(([a_ * x for x in f[1]], idx[i]))
            elif f[0] == 'dl': dls.append(([a_ * f[1] * x for x in Xm], idx[i]))
            else: return None, 'second soft quadratic'
        hl = [t for t in hl if idx[t[0]] != 0]
        if len(hl) != 2 or any(idx[t[0]] < 0 for t in hl): return None, 'hard loop with %d lines / numerators' % len(hl)
        (ia, ca, Pa), (ib, cb, Pb) = hl
        Q = [Pa[m] / ca - Pb[m] / cb for m in range(3)]; Q2 = dot(Q, Q)
        if Q2 == 0: return None, 'scaleless hard bubble'
        v3s = {tuple(v) for v, a in dls}
        if len(v3s) != 1: return None, '%d Delta-line directions' % len(v3s)
        rec = '<|"type"->"S0","sign"->%d,"hard"->{%s},"bub"->{%d,%d,%s},"a0"->%d,"eik"->{%s},"v3"->%s,"b"->%d|>' % (
            sgn, ','.join('{%s,%d}' % (e, a) for e, a in hard), idx[ia], idx[ib], str(-Q2), idx[s_],
            ','.join('{%s,%d}' % (ms(v), a) for v, a in eiks), ms(list(v3s)[0]), sum(a for v, a in dls))
        return rec, None
    _, i1, i2, forms = c
    quads = {i: v for i, v in forms.items() if v[0][0] == 'quad'}
    for s1, s2 in [(1, 1), (1, -1)]:
        ok = True; inner = []; hard = []; eiks = []; dls = []; kq = 0
        for i, (f, (t1, t2)) in forms.items():
            if f[0] == 'hard': hard.append((-f[1], idx[i])); continue
            onK = (t1 * s1 == t2 * s2) and t1 != 0
            if f[0] == 'quad':
                if onK: kq += idx[i]
                else: ok = False
            elif onK:
                tK = t1 * s1   # mom = tK K + P'
                if f[0] == 'eik': eiks.append(([tK * x for x in f[1]], idx[i]))
                else: dls.append(([tK * f[1] * x for x in Xm], idx[i]))
            elif f[0] == 'eik' and (t1 == 0 or t2 == 0):
                inner.append((i, [(t1 * s1 if t1 != 0 else t2 * s2) * x for x in f[1]], idx[i], 'x' if t1 != 0 else 'y'))
            else: ok = False
        if not ok or len(inner) > 1: continue
        v3s = {tuple(v) for v, a in dls}
        if len(v3s) != 1: continue
        ax, ay = idx[i1], idx[i2]; vin = [0, 0, 0]; cin = 0
        if inner:
            _, vin, cin, side = inner[0]
            if side == 'y': ax, ay = ay, ax
        rec = '<|"type"->"N1g","sign"->%d,"hard"->{%s},"inner"->{%d,%d,%s,%d},"kq"->%d,"eik"->{%s},"v3"->%s,"b"->%d|>' % (
            sgn, ','.join('{%s,%d}' % (e, a) for e, a in hard), ax, ay, ms(vin), cin, kq, ','.join('{%s,%d}' % (ms(v), a) for v, a in eiks),
            ms(list(v3s)[0]), sum(a for v, a in dls))
        return rec, None
    # N3 (iterated): l1' = s1 l1, l2' = s2 l2; lines on l1' alone: eikonals (hard ok); on l2' alone: eikonals or Delta-lines;
    # coupling lines on l1' + l2': Delta-lines only, one direction v3.  Inner J over l1' with Delta' = -s - 2 v3.l2' -> outer J over l2'.
    if len(quads) == 0:
        for s1, s2 in [(1, 1), (1, -1), (-1, 1), (-1, -1)]:
            ok = True; hard = []; e1 = []; e2 = []; dl2 = []; dlc = []
            for i, (f, (t1, t2)) in forms.items():
                if f[0] == 'hard': hard.append((-f[1], idx[i])); continue
                u1, u2 = t1 * s1, t2 * s2
                if u2 == 0 and f[0] == 'eik': e1.append(([u1 * x for x in f[1]], idx[i]))
                elif u1 == 0 and f[0] == 'eik': e2.append(([u2 * x for x in f[1]], idx[i]))
                elif u1 == 0 and f[0] == 'dl': dl2.append(([u2 * f[1] * x for x in Xm], idx[i]))
                elif u1 == u2 and f[0] == 'dl': dlc.append(([u1 * f[1] * x for x in Xm], idx[i]))
                else: ok = False
            v3s = {tuple(v) for v, a in dl2 + dlc}
            if not ok or not dlc or len(v3s) != 1: continue
            rec = '<|"type"->"N3","sign"->%d,"hard"->{%s},"a1"->%d,"eik1"->{%s},"a2"->%d,"eik2"->{%s},"v3"->%s,"bc"->%d,"b2"->%d|>' % (
                sgn, ','.join('{%s,%d}' % (e, a) for e, a in hard), idx[i1], ','.join('{%s,%d}' % (ms(v), a) for v, a in e1), idx[i2],
                ','.join('{%s,%d}' % (ms(v), a) for v, a in e2), ms(list(v3s)[0]), sum(a for v, a in dlc), sum(a for v, a in dl2))
            return rec, None
    # N2 (x111d): theta of three soft quadratics, one linear direction on each momentum
    q3 = {v[1] for v in quads.values()}
    if len(q3) == 1 and all(abs(x) == 1 for x in list(q3)[0]):
        q1, q2 = list(q3)[0]
        lin = {0: [], 1: [], 2: []}; hard = []; ok = True
        aq = [idx[i1], idx[i2], sum(idx[i] for i in quads)]
        for i, (f, (t1, t2)) in forms.items():
            if f[0] == 'hard': hard.append((-f[1], idx[i])); continue
            if f[0] == 'quad': continue
            if t2 == 0 and t1 != 0: j, t = 0, Fr(t1)
            elif t1 == 0 and t2 != 0: j, t = 1, Fr(t2)
            elif t1 * q2 == t2 * q1 and t1 != 0: j, t = 2, Fr(t1, q1)
            else: ok = False; break
            if f[0] == 'eik': lin[j].append(('e', [t * x for x in f[1]], idx[i]))
            else: lin[j].append(('d', [t * f[1] * x for x in Xm], idx[i]))
        if ok and min(aq) > 0 and all(e[2] > 0 for j in lin for e in lin[j]):
            ds = [j for j in lin if any(e[0] == 'd' for e in lin[j])]
            if len(ds) == 1 and all(e[0] == 'd' for e in lin[ds[0]]) and all(lin[j] and all(e[0] == 'e' for e in lin[j]) for j in lin if j != ds[0]):
                ju = ds[0]; jw, jn = [j for j in (0, 1, 2) if j != ju]
                r = [-q1, -q2, 1]; eu, ew, en = r[ju], r[jw], -r[jn]      # eu m_u + ew m_w = en m_n
                v3s = {tuple(eu * x for x in e[1]) for e in lin[ju]}
                if len(v3s) == 1:
                    rec = '<|"type"->"N2","sign"->%d,"hard"->{%s},"quad"->{%d,%d,%d},"vX"->%s,"cX"->%d,"eikw"->{%s},"eikn"->{%s}|>' % (
                        sgn, ','.join('{%s,%d}' % (e, a) for e, a in hard), aq[ju], aq[jw], aq[jn], ms(list(list(v3s)[0])), sum(e[2] for e in lin[ju]),
                        ','.join('{%s,%d}' % (ms([ew * x for x in e[1]]), e[2]) for e in lin[jw]),
                        ','.join('{%s,%d}' % (ms([en * x for x in e[1]]), e[2]) for e in lin[jn]))
                    return rec, None
    # N4 (x111h): soft kite
    r4 = n4(idx, i1, i2, forms)
    if r4[0] is not None: return r4
    r5 = n5(idx, i1, i2, forms)
    if r5[0] is not None: return r5
    return None, 'not N1/N2/N3/N4/N5' + ('' if r4[1] is None else ' (' + r4[1] + ')') + ('' if r5[1] is None else ' (' + r5[1] + ')')
def n5(idx, i1, i2, forms):
    sgn = (-1) ** sum(idx); hard = []
    cls = {(1, 0): [('quad', None, idx[i1], 1)], (0, 1): [('quad', None, idx[i2], 1)]}
    for i, (f, (t1, t2)) in forms.items():
        if f[0] == 'hard': hard.append((-f[1], idx[i])); continue
        if idx[i] < 0: return None, 'N5: numerator on a soft line'
        t = (t1, t2); key = t if (t[0], t[1]) > (0, 0) or t in cls else (-t[0], -t[1])
        o = 1 if key == t else -1
        if f[0] == 'quad': cls.setdefault(key, []).append(('quad', None, idx[i], o)); continue
        vec = f[1] if f[0] == 'eik' else [f[1] * x for x in Xm]
        cls.setdefault(key, []).append((f[0], vec, idx[i], o))
    if len(cls) != 3 or any(abs(x) != 1 for k in cls for x in k if k not in ((1, 0), (0, 1))): return None, None
    if any(e[2] != 1 for k in cls for e in cls[k]): return None, 'N5: index other than 1 on a soft line'
    quadK = [k for k in cls if any(e[0] == 'quad' for e in cls[k])]
    if len(quadK) != 2 or any(sum(e[0] == 'quad' for e in cls[k]) != 1 for k in quadK): return None, None
    kW = [k for k in cls if k not in quadK][0]
    lin = lambda k: [e for e in cls[k] if e[0] != 'quad']
    W = lin(kW); dW = [e for e in W if e[0] == 'dl']; eW = [e for e in W if e[0] == 'eik']
    if len(dW) != 1 or len(eW) != 2 or any(e[0] == 'dl' for k in quadK for e in cls[k]): return None, 'N5: side content'
    for kS, kK in [(quadK[0], quadK[1]), (quadK[1], quadK[0])]:
        rW = None
        for rK in (1, -1):
            for rw in (1, -1):
                if all(rK * kK[m] - kS[m] == rw * kW[m] for m in range(2)): rW = rw; rKK = rK
        if rW is None: continue
        vS = [list(e[1]) for e in lin(kS)]; vK = [[rKK * e[3] * x for x in e[1]] for e in lin(kK)]
        vS = [[e[3] * x for x in e[1]] for e in lin(kS)]
        vW = [[rW * e[3] * x for x in e[1]] for e in eW]; v3 = [rW * dW[0][3] * x for x in dW[0][1]]
        neg = lambda v: [-x for x in v]
        same = lambda A, B: sorted(map(tuple, A)) == sorted(map(tuple, B))
        if len(vS) == 2 and not vK and same(vW, [neg(vS[0]), neg(vS[1])]):
            v1, v2 = vS; var = 'a'; P = 2 * dot(v1, v2); Bk = -2 * dot(v1, v3); Bp = -2 * dot(v2, v3)
        elif len(vS) == 1 and len(vK) == 1 and same(vW, [neg(vS[0]), vK[0]]):
            va, vb = vS[0], vK[0]; var = 'b'; P = -2 * dot(va, vb); Bk = -2 * dot(va, v3); Bp = 2 * dot(vb, v3)
        else: continue
        if P == 0 or Bk == 0 or Bp == 0: return None, 'N5: vanishing invariant'
        return '<|"type"->"N5","var"->"%s","sign"->%d,"hard"->{%s},"P"->%s,"Bk"->%s,"Bp"->%s|>' % (
            var, sgn, ','.join('{%s,%d}' % (e, a) for e, a in hard), P, Bk, Bp), None
    return None, 'N5: eikonal pattern'
def n4(idx, i1, i2, forms):
    sgn = (-1) ** sum(idx); hard = []; lines = [((1, 0), ('quad',), idx[i1]), ((0, 1), ('quad',), idx[i2])]
    for i, (f, (t1, t2)) in forms.items():
        if f[0] == 'hard': hard.append((-f[1], idx[i])); continue
        if idx[i] < 0: return None, 'numerator on a soft line'
        lines.append(((t1, t2), f, idx[i]))
    combs = {(t[0] * (1 if (t[0], t[1]) > (0, 0) else -1), t[1] * (1 if (t[0], t[1]) > (0, 0) else -1)) for t, f, a in lines if t[0] != 0 and t[1] != 0}
    if len(combs) != 1 or any(abs(x) != 1 for x in list(combs)[0]): return None, None
    c1, c2 = list(combs)[0]
    cls = {(1, 0): [], (0, 1): [], (c1, c2): []}
    for t, f, a in lines:
        key = t if t in cls else (-t[0], -t[1])
        if key not in cls: return None, None
        cls[key].append((1 if key == t else -1, f, a))
    lin = lambda k: [e for e in cls[k] if e[1][0] != 'quad']
    qa = lambda k: sum(e[2] for e in cls[k] if e[1][0] == 'quad')
    ks = [k for k in cls if not lin(k)]
    if len(ks) != 1 or qa(ks[0]) != 1: return None, None
    kK = ks[0]; sides = [k for k in cls if k != kK]
    # orientation sig[k]: class base momentum = sig[k] * l_side with K = l1 + l2
    if kK == (c1, c2): sig = {(1, 0): c1, (0, 1): c2}
    elif kK == (1, 0): sig = {(c1, c2): c1, (0, 1): -c1 * c2}
    else: sig = {(c1, c2): c2, (1, 0): -c1 * c2}
    vs = []
    for k in sides:
        e = [x for x in lin(k) if x[1][0] == 'eik']; d = [x for x in lin(k) if x[1][0] == 'dl']
        if len(e) != 1 or len(d) != 1 or len(lin(k)) != 2 or e[0][2] != 1 or d[0][2] != 1 or qa(k) not in (0, 1): return None, 'N4 side content'
        ve = [e[0][0] * sig[k] * x for x in e[0][1][1]]; vd = [d[0][0] * sig[k] * d[0][1][1] * x for x in Xm]
        vs.append((ve, vd, qa(k)))
    (v1, v4, q1), (v6, v5, q2) = vs
    if (q1, q2) == (0, 0): return None, 'N4 without side quadratics'
    if any(v5[m] != -v4[m] for m in range(3)): return None, 'N4 Delta directions not opposite'
    A = 2 * dot(v1, v4); B = 2 * dot(v5, v6); C = -2 * dot(v1, v6)
    if A == 0 or B == 0 or C == 0: return None, 'N4 vanishing invariant'
    rec = '<|"type"->"N4","sign"->%d,"hard"->{%s},"aq"->{%d,%d},"A"->%s,"B"->%s,"C"->%s|>' % (
        sgn, ','.join('{%s,%d}' % (e, a) for e, a in hard), q1, q2, A, B, C)
    return rec, None
if __name__ == '__main__':
    regS = {}
    for l in open('allch_e_local/regions_g.txt'):
        p = l.split()
        if p[0] == 'REG' and p[1] in fams_want and p[3] != 'NA':
            regS[(p[1], p[2])] = {round(float(a.split(':')[0])): round(float(a.split(':')[1])) for a in p[3].split(',')}
    fn = 'allch_e_local/eiki_%s.txt' % '_'.join(fams_want)
    with open(fn, 'w') as fo:
        for f, i, ix in rows:
            if f not in fams_want or (f, i) not in regS: continue
            cen = regS[(f, i)]
            if not any(l <= -2 for l in cen): continue
            idx = list(map(int, ix.split(',')))
            facets, cs = cands(f, idx)
            for lam in [l for l in cen if l <= -2]:
                kmin = cen[lam]; fs = {x[2] for x in facets if x[0] == lam and x[1] == kmin}
                recs = {}; whys = []
                for c in cs:
                    if c[0] != lam or c[1] != kmin or c[2] in recs: continue
                    rc, why = recipe(f, idx, c[3])
                    if rc is None: whys.append(why)
                    else: recs[c[2]] = rc
                if lam == -2 and not recs: continue   # x111c: lambda = -2 rows only where every facet at kmin is soft x hard
                if set(recs) != fs: fo.write('EIKNO %s %s %d %d of %d facets; %s\n' % (f, i, lam, len(recs), len(fs), '; '.join(sorted(set(whys))))); continue
                fo.write('EIK %s %s %s %d %d {%s}\n' % (f, i, ix, lam, kmin, ','.join(recs.values())))
    print(open(fn).read())

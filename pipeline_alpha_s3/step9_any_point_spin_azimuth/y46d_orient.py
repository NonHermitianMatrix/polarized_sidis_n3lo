# y46d_orient.py (2026-12-23): side of the loop for every two-particle cut of the stored forward diagrams (e40_amps(_ch).m, distinct
# in/out momenta: left = pi, qi, ko; right = po, qo, ki; P = pi + qi - ko = po + qo - ki).
# For a 2-cut {x1, x2} (given in forward momenta in "Cuts"): the cut lines are identified among the propagators (their difference or
# sum must be a multiple of P in the distinct momenta); the loop = lines whose loop vector is not parallel to that of the cut.  Each
# loop line is written as beta*l' + alpha*(cut momentum) + external; the DIFFERENCES of the external parts between loop lines do not
# depend on the routing.  Only left momenta in them: L (loop on the amplitude side); only right: R; none: A (the loop sees P and the
# cut momenta only, a function of s23); both: X.
# usage: python3 -I y46d_orient.py <amps file> [out file]
import re, sys, collections
from fractions import Fraction as Fr
SY = ['l1', 'l2', 'pi', 'qi', 'ki', 'po', 'qo', 'ko']; EX = SY[2:]
def lin(s):
    d = dict.fromkeys(SY, 0)
    for m in re.finditer(r'([+-]?)(\d*)\*?([a-z]+\d?)', s):
        sg, n, v = m.groups()
        if v not in d: raise ValueError('symbol ' + v + ' in ' + s)
        d[v] += (-1 if sg == '-' else 1) * (int(n) if n else 1)
    return d
def fwd(d): return (d['l1'], d['l2'], d['pi'] + d['po'], d['qi'] + d['qo'], d['ki'] + d['ko'])
def neg(t): return tuple(-y for y in t)
def det(a, b): return a[0] * b[1] - a[1] * b[0]
def sides(e):   # e: dict over EX -> (left content, right content)
    return ((e['pi'] + e['ko'], e['qi'] + e['ko']), (e['po'] + e['ki'], e['qo'] + e['ki']))
def classify(cl, props):
    f1, f2 = fwd(cl[0]), fwd(cl[1]); v = f1[:2]
    if v == (0, 0) or det(v, f2[:2]) != 0: return '?'
    best = None
    for a in props:
        for sa in (1, -1):
            if tuple(sa * y for y in fwd(a)) != f1: continue
            for b in props:
                if b is a: continue
                for sb in (1, -1):
                    if tuple(sb * y for y in fwd(b)) != f2 and tuple(sb * y for y in fwd(b)) != neg(f2): continue
                    # cut lines: a and b flow through the cut, so sa*a -+ sb*b is a multiple of P (no left, no right content)
                    for sg in (1, -1):
                        dd = {k: sa * a[k] + sg * sb * b[k] for k in EX}
                        if sa * a['l1'] + sg * sb * b['l1'] == 0 and sa * a['l2'] + sg * sb * b['l2'] == 0 and sides(dd) == ((0, 0), (0, 0)):
                            best = (a, sa, b); break
                    if best: break
                if best: break
            if best: break
        if best: break
    if not best: return 'n'
    a, sa, b = best; e1 = {k: sa * a[k] for k in EX}
    u = (1, 0) if det(v, (1, 0)) != 0 else (0, 1); dv = det(v, u)
    loops = []
    for p in props:
        w = (p['l1'], p['l2'])
        if det(v, w) == 0: continue
        al = Fr(det(w, u), dv); be = Fr(det(v, w), dv)          # w = al*v + be*u
        loops.append({k: (p[k] - al * e1[k]) / be for k in EX})
    if not loops: return '0'
    left = right = False
    for c in loops[1:]:
        l, r = sides({k: c[k] - loops[0][k] for k in EX})
        left |= l != (0, 0); right |= r != (0, 0)
    return 'X' if left and right else 'L' if left else 'R' if right else 'A'
txt = open(sys.argv[1]).read()
pos = [m.start() for m in re.finditer(r'<\|\s*"Index"\s*->', txt)] + [len(txt)]
pat = collections.Counter(); rows = []
for a0, b0 in zip(pos[:-1], pos[1:]):
    e = re.sub(r'\s+', '', txt[a0:b0]); idx = int(re.match(r'<\|"Index"->(\d+)', e).group(1))
    cs = re.search(r'"Cuts"->\{(.*?)\},"Rank"', e).group(1)
    cuts = [(int(n), [lin(x) for x in body.split(',')]) for n, body in re.findall(r'\{(\d),\{([^}]*)\}\}', cs)]
    props = [lin(x) for x in re.findall(r'PropagatorDenominator\[Momentum\[([^\],]*),D\],0\]', e)]
    res = [classify(cl, props) for n, cl in cuts if n == 2]
    pat[''.join(sorted(res)) if res else '-'] += 1; rows.append('%d: %s' % (idx, ' '.join(res)))
print(sys.argv[1].split('/')[-1], 'diagrams', len(rows), '| ' + '  '.join('%s %d' % kv for kv in sorted(pat.items(), key=lambda x: -x[1])))
if len(sys.argv) > 2: open(sys.argv[2], 'w').write('\n'.join(rows) + '\n')

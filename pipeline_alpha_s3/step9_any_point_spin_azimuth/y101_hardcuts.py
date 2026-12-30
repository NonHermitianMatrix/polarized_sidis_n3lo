# y101_hardcuts.py (2026-12-24): for a two-loop family with two pairs (lines differing by P = p1+p2-p3), the two-line cuts of the
# virtual loop that can carry an absorptive part outside the s23 channel when one pair is cut.
# With pair pi cut (on-shell a, b, a + b = P) the lines of the other loop are those whose loop part is not parallel to that of the pair;
# two of them, i and j, differ (after aligning the sign of the free loop momentum) by d = n a + e, e in span(p1, p2, p3).  A cut {i, j}
# exists iff d^2 > 0 on the whole phase space of a:
#   n = 0: d^2 from the invariants (s for +-(p1+p2); s23 for +-P is the s23 channel and is left out);
#   n = +-1 (d = +-(a + e)): (a + p3)^2 > 0 and (a - p1 - p2)^2 = (b + p3)^2 > 0;  e in {-p1, -p2, -p3, p3-p1, p3-p2}: < 0;  e in {0, -P}: 0.
# Anything else is printed as UNKNOWN.   usage: python3 -I y101_hardcuts.py <family>=<prop1>|<prop2>|... a b c d  (pairs, 1-based) ...
import sys, re, itertools
from fractions import Fraction as Fr
S, T, Y = Fr(61, 20), Fr(-13, 25), Fr(3, 10)
G = {('p1', 'p1'): 0, ('p2', 'p2'): -1, ('p3', 'p3'): 0, ('p1', 'p2'): (1 + S) / 2, ('p1', 'p3'): (1 + S - Y + T) / 2, ('p2', 'p3'): (-1 - T) / 2}
def dot(u, v):
    r = 0
    for i, x in enumerate(('p1', 'p2', 'p3')):
        for j, y in enumerate(('p1', 'p2', 'p3')):
            r += u[i] * v[j] * G[(x, y) if (x, y) in G else (y, x)]
    return r
def parse(s):
    v = {'k1': 0, 'k2': 0, 'p1': 0, 'p2': 0, 'p3': 0}
    for sg, nm in re.findall(r'([+-]?)(k1|k2|p1|p2|p3)', s): v[nm] += -1 if sg == '-' else 1
    return (v['k1'], v['k2']), (v['p1'], v['p2'], v['p3'])
P = (1, 1, -1)
def cls_e(n, e):
    # class of d = n a + e (n in {0, 1}); returns '+', '-', '0', 'P' (the s23 channel), or 'UNKNOWN'
    if n == 0:
        if e in (P, tuple(-x for x in P)): return 'P'
        v = dot(e, e); return '+' if v > 0 else ('-' if v < 0 else '0')
    tab = {(0, 0, 1): '+', (-1, -1, 0): '+', (-1, 0, 0): '-', (0, -1, 0): '-', (0, 0, -1): '-', (-1, 0, 1): '-', (0, -1, 1): '-', (0, 0, 0): '0', (-1, -1, 1): '0'}
    return tab.get(e, 'UNKNOWN')
def hard_pairs(lines, pr):
    # lines: list of (loop part, ext); pr = (i, j) 0-based, the cut pair.  Returns {frozenset({i, j}): class} for the other loop.
    (l1, e1), (l2, e2) = lines[pr[0]], lines[pr[1]]
    assert l1 == l2, "pair lines with opposite loop sign"
    if tuple(x - y for x, y in zip(e1, e2)) == tuple(-x for x in P): e1, e2 = e2, e1      # a = Lp + e1 outgoing, Lp + e2 = a - P = -b
    assert tuple(x - y for x, y in zip(e1, e2)) == P, "not a pair"
    Lp = l1                                   # loop part of the pair; a := Lp + e1 (on shell), so Lp = a - e1
    # second on-shell line: sg*(Lp) + e2 = sg*a + (e2 - sg*e1) must be -+b or +-(a - P) ... only its being on shell is used
    m = (0, 1) if Lp[0] != 0 else (1, 0)      # a loop direction independent of Lp
    det = Lp[0] * m[1] - Lp[1] * m[0]
    out = {}
    vl = []
    for i, (l, e) in enumerate(lines):
        v = Fr(l[0] * m[1] - l[1] * m[0], det); u = Fr(Lp[0] * l[1] - Lp[1] * l[0], det)      # l = v Lp + u m
        if u != 0: vl.append((i, int(u), int(v), e))
    for (i, ui, vi, ei), (j, uj, vj, ej) in itertools.combinations(vl, 2):
        s = ui * uj                                                    # +-1
        n = vi - s * vj; e = tuple(x - s * y for x, y in zip(ei, ej))  # d = n Lp + e = n a + (e - n e1)
        e = tuple(x - n * y for x, y in zip(e, e1))
        if n < 0: n, e = -n, tuple(-x for x in e)
        if n > 1: out[frozenset((i, j))] = 'UNKNOWN'; continue
        c = cls_e(n, e)
        if n == 1 and c == 'UNKNOWN':                                  # try with b = P - a:  a + e = -(b - P - e)  ->  b + e', e' = -P - e
            c = cls_e(1, tuple(-p - x for p, x in zip(P, e)))
        out[frozenset((i, j))] = c
    return out
if __name__ == "__main__":
    args = sys.argv[1:]
    while args:
        fam, props = args[0].split('='); lines = [parse(x) for x in props.strip('|').split('|')]; pr = [(int(args[1]) - 1, int(args[2]) - 1), (int(args[3]) - 1, int(args[4]) - 1)]; args = args[5:]
        res = []
        for k, p in enumerate(pr):
            hp = hard_pairs(lines, p)
            res.append("pair %d %s cut: hard cuts %s%s" % (k + 1, [x + 1 for x in p], sorted("".join(str(i + 1) for i in sorted(q)) for q, c in hp.items() if c == '+'),
                       "" if 'UNKNOWN' not in hp.values() else " UNKNOWN " + str(sorted("".join(str(i + 1) for i in sorted(q)) for q, c in hp.items() if c == 'UNKNOWN'))))
        print(fam, "|", " | ".join(res))

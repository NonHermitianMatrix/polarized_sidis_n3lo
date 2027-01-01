# compare_with_published.py: integrates our functions over s23 and compares with the published F_L
# compare_with_published.py (2026-12-31): our O(as^3) hats integrated over s23 at fixed x = 20/81, z = 323/405 against the published third-order F_L of arXiv:2612.41861.
# F_L combination: published component "FL" = 2x (C2 - C1) in (as/4pi)^3; ours: 2x (4 pi)^3 K Int ds23 (F2/x - 2 F1), K fixed at order as (C1 = 8 CF x z in as/4pi).
import json, pickle, sys, re, os
from fractions import Fraction as Fr
from mpmath import mp, mpf, mpc, log, pi, nstr, mpmathify
HERE = os.path.dirname(os.path.abspath(__file__)); mp.dps = 30; x, z = mpf(20)/81, mpf(323)/405; s = (1-x)/x; Y = mpf(2501)/4050; t0 = -(1-z)*(1+s); CF = mpf(4)/3; D = sys.argv[1] if len(sys.argv) > 1 else '.'
v = 1+s+t0; f1 = -2*(s*s+t0*t0+2*v)/(s*t0)+4*v/(1+s)**2; f2 = -4*x*(s*s+t0*t0+2*v)/(s*t0)+24*x**3*v; K = 8*CF*x*z/(CF/(2*pi**2)*(f2/x-2*f1))/(4*pi)   # C1 (as/4pi) = K hatLO as
W = json.load(open(HERE+'/integration_rule/line_weights.json')); H = {}
for l in open(HERE+'/our_functions_on_line/function_values.txt'):
    y, ch, r, m, val = l.split(); H.setdefault((ch, tuple(map(int, m.split(',')))), {}).setdefault(Fr(y), {})[r] = mpmathify(val.replace('*^', 'e'))
def FL(d): return d.get('F2', 0)/x-2*d.get('F1', 0)
dist = {c: json.load(open(HERE+'/terms_at_s23_zero/terms_%s.json' % f)) for c, f in (('qq', 'qq'), ('qg', 'qg'), ('gq', 'gq'))}
dist['gg'] = json.load(open(HERE+'/terms_at_s23_zero/terms_gg.json'))
res = {}
for (ch, m), d in sorted(H.items()):
    c = dict(L=[mpf(0)]*4, D=mpf(0))
    if ch in dist:           # NFg = 1 + cm1: coefficient of NFg^g
        for g in range(3):
            from math import comb
            if m[2] == 0 and m[1] <= g:
                k = '%d,%d' % (m[0], g); q = lambda n: comb(g, m[1])*FL({F: mpf(dist[ch][F].get(n, {}).get(k, 0)) for F in ('F1', 'F2')})
                c['D'] += q('Delta'); c['L'] = [a+q('L%d' % n) for n, a in enumerate(c['L'])]
    r = {}
    for rule in ('tp17', 'tp21', 'tq21'):
        ys = [Fr(q) for q in W['y'][rule]]
        if any(q not in d for q in ys): continue
        r[rule] = c['D']+Y*sum(mpf(w)*(FL(d[q])-sum(l*log(mpf(q.numerator)/q.denominator/Y)**n for n, l in enumerate(c['L']))*q.denominator/q.numerator) for w, q in zip(W['w'][rule], ys))
    res[ch, m] = {k: 2*x*(4*pi)**3*K*q for k, q in r.items()}
# ours in the charge structures of the paper: e_i^2, S2, e_i S1 (S1 = e_i (1 + cm1), S2 = e_i^2 (1 + cm2)); gg: S2, S1^2; q -> q': cm1 = e_j/e_i, cm2 = e_j^2/e_i^2 themselves
def get(ch, m, k): return res.get((ch, m), {}).get(k, mpf(0))
for ch, comps in (('qqbar', {'e': 'qqbar'}), ('gg', {'S2': 'gg', 'S1S1': 'gg_eSum2'}), ('qq', {'e': 'qqNS', 'S2': 'qqPS', 'S1': 'qq_eSum'}), ('qg', {'e': 'qg', 'S2': 'qgPS', 'S1': 'qg_eSum'}), ('gq', {'e': 'gq', 'S2': 'gqPS', 'S1': 'gq_eSum'}), ('qp', {'e': 'qqp1', 'S2': 'qqp2', 'S1': 'qqp3'}), ('qpb', {'e': 'qqbarp1', 'S2': 'qqbarp2', 'S1': 'qqbarp3'})):
    for st, comp in comps.items():
        P = [mpf(q) for q in pickle.load(open(D+'/pub/pub_%s.pkl' % comp, 'rb'))] if os.path.exists(D+'/pub/pub_%s.pkl' % comp) else None
        for a in range(3):
            for k in ('tp17', 'tp21', 'tq21'):
                if not any(k in q for (c, m), q in res.items() if c == ch): continue
                S2, S1, S11 = get(ch, (a, 0, 1), k), get(ch, (a, 1, 0), k), get(ch, (a, 2, 0), k)
                o = {'S2': S2, 'S1': S1, 'S1S1': S11, 'e': get(ch, (a, 0, 0), k)-(0 if ch in ('qp', 'qpb') else S2+S1-S11)}[st]
                if abs(o) < 1e-20 and not (P and abs(P[a]) > 1e-12): continue
                p = mpf(P[a]) if P else None; print('%-6s %-4s nf^%d  %-5s ours %-20s' % (ch, st, a, k, nstr(o, 12)), 'published %-20s ratio-1 %s' % (nstr(p, 12), nstr(o/p-1, 3) if p else '-') if P else '', flush=True)

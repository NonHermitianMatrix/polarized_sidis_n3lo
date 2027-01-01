# compare_flavour_change_polarized.py: q -> q' and q -> qbar' with polarized partons against the qq and q qbar functions
# compare_flavour_change_polarized.py <pt> ..: = compare_flavour_change.py for the helicity blocks (hatqoHH, hat518HH; no small-qT prediction): the new channels q -> q' (qp), q -> qbar' (qpb) from hatqo_<pt>.m (cm1 = r, cm2 = r^2, r = e_q'/e_q):
# (a) pole residuals, (b) sum at r = 1 per power of N against the parity rule on hat518_<pt>.m, (c) values at N = 3, (d) small-qT prediction prediction_flavour_change.json
import re, sys, json, os
from mpmath import mp, mpf, matrix, lu_solve, nstr, pi
mp.dps = 40; pw = list(range(-4, 5)); Ns = list(range(2, 11)); A = matrix([[mpf(N)**k for k in pw] for N in Ns])
def load(f): t = re.sub(r'\s+', ' ', open(f).read().replace('\\\n', '')); return t, t.index('"hats" ->')
def expr(T, ch, r):
    t, i0 = T; i = t.index('"%s" -> <|' % ch, i0); i = t.index('"%s" -> ' % r, i)+8; d = 0; j = i
    while not (d == 0 and t[j] in ',|'): d += t[j] in '(['; d -= t[j] in ')]'; j += 1
    e = re.sub(r'`[\d.]*', '', t[i:j]).replace('*^', 'e').replace('^', '**').replace('[', '(').replace(']', ')')
    e = re.sub(r'(?<![\w.])(\d+\.?\d*(?:e-?\d+)?)(?![\w.])', r'M("\1")', e); return compile(re.sub(r'\*\*M\("(\d+)"\)', r'**\1', e), 'h', 'eval')
def f(c, N, nf, a, b): return eval(c, dict(M=mpf, SUNN=mpf(N), Nf=mpf(nf), cm1=mpf(a), cm2=mpf(b), Pi=pi, Indeterminate=mpf('nan')))
def dec(h): return lu_solve(A, matrix([h(N) for N in Ns]))
pred = json.load(open('prediction_flavour_change.json'))
for pt in sys.argv[1:]:
    n, o = load('hatqoHH_%s.m' % pt), load('hat518HH_%s.m' % pt) if os.path.exists('hat518HH_%s.m' % pt) else None
    i = n[0].index('"poleResidual"'); print('=====', pt, '\n poles', n[0][i:i+260])
    for ch, old in (('qp', 'qq'), ('qpb', 'qqbar')):
        for r in ('F1', 'F2'):
            c = expr(n, ch, r); g = lambda N, nf, k: {0: f(c, N, nf, 0, 0), 1: f(c, N, nf, 1, 0)-f(c, N, nf, 0, 0), 2: f(c, N, nf, 0, 1)-f(c, N, nf, 0, 0)}[k]
            for k in range(3):
                v = g(3, 0, k); w = g(3, 1, k)-v; ps = pred.get('%s %s F1 %s' % (pt.split('_')[-1], ch, {0: '1', 2: 'r2', 1: '-'}[k])) if False else None
                print(' %s %s r^%d: %s  Nf: %s' % (ch, r, k, nstr(v, 16), nstr(w, 10)), ('  prediction %s  ratio-1 %s' % (ps, nstr(v/mpf(ps)-1, 3))) if ps else '')
            if o:
                q = expr(o, old, r); h0 = lambda N: f(q, N, 0, 0, 0); P = dec(lambda N: 3*h0(N)-f(q, N, 0, 1, 0)-f(q, N, 0, 0, 1)); S = dec(lambda N: sum(g(N, 0, k) for k in range(3)))
                print('   r = 1, powers of N: new ', {k: nstr(S[i], 13) for i, k in enumerate(pw) if abs(S[i]) > 1e-15}); print('                      rule', {k: nstr(P[i], 13) for i, k in enumerate(pw) if k % 2 == 0 and abs(P[i]) > 1e-15})

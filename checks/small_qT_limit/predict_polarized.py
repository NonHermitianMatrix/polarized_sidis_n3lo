# predict_polarized.py: writes the prediction for one or two polarized partons
# predict_polarized.py <s23 num> <s23 den> (2026-12-29): predictions of tmd_factorization_polarized.py at (61/20,-13/25,s23), N = 3, order alpha_s^3, coefficient of Nf^0 and Nf^1 and of the charge weights
# (values for Nf = 1, 2; the order is linear in Nf).  Normalization as hat F1 of predict_unpolarized.py; a structure function normalized as 2 x F1 at leading power is 2 x times the value.
import sys, json
from mpmath import mpf, mp, nstr, pi, zeta
from tmd_factorization import P, load, split, mul, lin, ft
from tmd_factorization_polarized import hel
s, t, y = mpf(61)/20, -mpf(13)/25, mpf(sys.argv[1])/mpf(sys.argv[2]); de = -(s*t+y); x = 1/(1+s); z = (s+1+t-y)/(s+1); q2 = de/(z*(s+1)); N = 3
def tabs(nf):
    r = {}
    u = {k: split(v) for k, v in load('TMDPDF.m', 'TMDpdf', 'x', x, nf).items()}; r['f'] = {'q': u['qq'], 'b': u['qqb'], 'p': u['qqp'], 'pb': u['qqbp'], 'g': u['qg']}
    u = {k: split(v) for k, v in load('TMDFF.m', 'TMDFF', 'z', z, nf).items()}; r['D'] = {'q': u['qq'], 'b': u['qbq'], 'p': u['qpq'], 'pb': u['qbpq'], 'g': u['gq']}
    d = lambda p, c: P({k: v*c for k, v in p.d.items()})
    _, g = hel('dPDFMSb.m', 'dPDFMSb', 'x', x, nf); r['df'] = {k: split(v) for k, v in {'q': g['v']+g['sea'], 'b': g['vb']+g['sea'], 'p': g['sea'], 'pb': g['sea'], 'g': d(g['qg'], 1/(2*mpf(nf)))}.items()}
    _, g = hel('dFFMSb.m', 'dFFMSb', 'z', z, nf); r['dD'] = {k: split(v) for k, v in {'q': g['v']+g['sea'], 'b': g['vb']+g['sea'], 'p': g['sea'], 'pb': g['sea'], 'g': g['gq']}.items()}
    return r
H1 = (mpf(N)**2-1)/(2*N)*(-16 + 2*zeta(2)); a = 1/(4*pi)
def chan(F, G):
    o = {}
    def add(ch, m, i, j):
        f, g = F[i], G[j]; p = lin((1, mul(f[1], g[2])), (1, mul(f[2], g[1])), (H1, mul(f[1], g[1]))); v = 2/z*(ft(p, q2)*a**3 if p else mpf(0)); o[(ch, m)] = o.get((ch, m), 0) + v
    add('qq', '1', 'q', 'q'); add('qqbar', '1', 'q', 'b'); add('qqbar', '1', 'b', 'q')
    for i, m in (('q', '1'), ('b', '1'), ('p', 'cm2'), ('pb', 'cm2')): add('qg', m, i, 'g')
    for j, m in (('q', '1'), ('b', '1'), ('p', 'cm2'), ('pb', 'cm2')): add('gq', m, 'g', j)
    for m in ('1', 'cm2'): add('gg', m, 'g', 'g'); add('gg', m, 'g', 'g')
    add('qp', '1', 'q', 'p'); add('qp', 'cm2', 'p', 'q'); add('qpb', '1', 'q', 'pb'); add('qpb', 'cm2', 'pb', 'q')
    return o
T1, T2 = tabs(1), tabs(2); out = {}
for lab, i, j in (('UU', 'f', 'D'), ('EI', 'df', 'D'), ('EO', 'f', 'dD'), ('HH', 'df', 'dD')):
    c1, c2 = chan(T1[i], T1[j]), chan(T2[i], T2[j])
    for k in c1: out['%s %s %s' % (lab, k[0], k[1])] = [nstr(2*c1[k]-c2[k], 16), nstr(c2[k]-c1[k], 16)]
json.dump(out, open('prediction_polarized_%so%s.json' % tuple(sys.argv[1:3]), 'w'), indent=1)
print('delta', nstr(de, 4), 'x', nstr(x, 6), 'z', nstr(z, 6), 'qT2', nstr(q2, 5))
for k, v in out.items(): print('%-14s %-24s Nf: %s' % (k, v[0], v[1]))

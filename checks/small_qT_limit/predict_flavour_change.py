# predict_flavour_change.py: prediction at O(alpha_s^3) for q -> q' and q -> qbar'
# predict_flavour_change.py (2026-12-27, written before any O(as^3) value of these channels exists): small-qT prediction for u -> d (qp) and u -> dbar (qpb),
# F1 in units of alphaS^3 e_u^2, labels: 1 = e_u^2, r2 = (e_d/e_u)^2 ; the interference r = e_d/e_u has no leading term.
# Leading products at x, z < 1:  e_u^2 f1_{u<-u} g2_{d<-u}  and  e_d^2 f2_{d<-u} g1_{d<-d}.
import sys, json
from mpmath import nstr
from tmd_factorization import *
s, t = mpf(61)/20, -mpf(13)/25; x = 1/(1+s); out = {}
for a, b in ((317, 200), (158599, 100000)):
    y = mpf(a)/b; de = -(s*t+y); z = (s+1+t-y)/(s+1); q2 = de/(z*(s+1))
    f = {k: split(v) for k, v in load('TMDPDF.m', 'TMDpdf', 'x', x, 0).items()}; g = {k: split(v) for k, v in load('TMDFF.m', 'TMDFF', 'z', z, 0).items()}
    for ch, G, F in (('qp', 'qpq', 'qqp'), ('qpb', 'qbpq', 'qqbp')):
        for m, p in (('1', mul(f['qq'][1], g[G][2])), ('r2', mul(f[F][2], g['qq'][1]))):
            out['%so%s %s F1 %s' % (a, b, ch, m)] = nstr(2/z*ft(p, q2)/(4*pi)**3, 16)
json.dump(out, open('prediction_flavour_change.json', 'w'), indent=1); [print(k, v) for k, v in out.items()]

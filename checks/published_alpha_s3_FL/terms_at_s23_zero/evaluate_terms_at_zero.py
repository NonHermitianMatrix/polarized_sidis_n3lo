# evaluate_terms_at_zero.py: terms at s23 = 0 of qq, qg and gq on the line
# evaluate_terms_at_zero.py (2026-12-31): terms at s23 = 0 of the O(as^3) hats F1, F2 (unpolarized) at s = 61/20, t = -41/50 with B = 2501/4050 (upper end of the F_L line):
# coefficients L_n of [ln^n(s23/B)/s23]_+ and of delta(s23); N = 3, coefficients of Nf^a NFg^b, NFg = S1/e_i.
import sys, json
from mpmath import mp, mpf, pi, log
mp.dps = 30; import y06c_delta as d
s, t, B = mpf(61)/20, mpf(-41)/50, mpf(2501)/4050; ch = sys.argv[1]; out = {}; a = 1/(4*pi)
FS = d.FileSide('y04_out.pkl', s, t, 0, log(B)); r = d.delta3('y04_out.pkl', ch, s, t, 0, log(B))
def red(p):
    q = {}
    for (n, nf, g), v in p.c.items(): k = '%d,%d' % (nf, g); q[k] = q.get(k, mpf(0))+mpf(v.real)*mpf(3)**n
    return {k: mp.nstr(v, 22) for k, v in q.items() if abs(v) > 1e-25}
for F in ('F1', 'F2'):
    e = FS.out[(ch, F, '{1, 1}')]; out[F] = {'Delta': red(r[(F, '{1, 1}')]['total'])}
    for n in range(4): out[F]['L%d' % n] = red(FS.lp(e['L'][n], -4, 4, 2))
json.dump(out, open('y209_%s.json' % ch, 'w')); print(ch, json.dumps(out))

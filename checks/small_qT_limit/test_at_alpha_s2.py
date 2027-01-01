# test_at_alpha_s2.py: test of the prediction with the closed O(alpha_s^2) functions
import re, sys
from mpmath import mp, mpf, log, polylog, sqrt, pi, euler, zeta, nstr
from tmd_factorization import predict
import os; D = os.path.join(os.path.dirname(os.path.abspath(globals().get('__file__', 'x'))), '../../results/alpha_s2/hats_alpha_s2_')
def hat(ch, s, t, y, N=3):
    e = open(D + '%s.m' % ch).read().replace('\\\n', ''); e = re.sub(r'\s+', ' ', e)
    e = re.sub(r'"Form" -> "[^"]*",', '', e)
    strs = []; e = re.sub(r'"[^"]*"', lambda m: (strs.append(m.group(0)), '@%dS' % (len(strs)-1))[1], e)
    e = e.replace('<|', '\x01').replace('|>', '\x02').replace('{', '(').replace('}', ')').replace('\x01', '{').replace('\x02', '}')
    e = e.replace('[', '(').replace(']', ')').replace('->', ':').replace('^', '**')
    e = re.sub(r'(?<![\w.@])(\d+)(?![\w.])', r'M(\1)', e); e = re.sub(r'@(\d+)S', lambda m: strs[int(m.group(1))], e)
    s, t, y = mpf(s), mpf(t), mpf(y); Lam = sqrt((s+t)**2 + 4*y); Q = mpf(1)
    env = {'M': mpf, 'Q': Q, 's': s, 't': t, 's23': y, 'LG': log, 'LI': lambda n, a: polylog(int(n), a), 'Sqrt': sqrt, 'Log': log, 'cPi': pi, 'cE': euler, 'cL2': log(2), 'cZ3': zeta(3),
           'SUNN': mpf(N), 'alphaS': mpf(1), 'eq': mpf(1), 'eq2': mpf(1), 'chargeSum': mpf(1), 'mu': mpf(1), 'mu2': mpf(1), 'B': mpf(1), 'Nf': mpf(0), 'otherChargeMoment': lambda *a: mpf(0), 'Lam': Lam}
    env['LP1'] = log((Lam+s+t)/(Lam-s-t)); env['LP2'] = log((Lam+2+s+t)/(-Lam+2+s+t))
    d = eval(e, env); u = (mpf(1), mpf(1)); r = {}
    for h in ('F1', 'F2'):
        S = lambda k: sum(m[0]*Lam**int(m[1])*v for m, v in d[h][k].get(u, {}).items())
        r[h] = S('Regular') + S('L0')/y + S('L1')*log(y)/y
    return r
if __name__ == '__main__':
    s, t = mpf(61)/20, -mpf(13)/25
    if len(sys.argv) > 2: s, t = mpf(sys.argv[2]), mpf(sys.argv[3])
    for de in ('1e-3', '1e-5', '1e-9'):
        de = mpf(de); y = -s*t - de; x = 1/(1+s); z = (s+1+t-y)/(s+1); q2 = de/(z*(s+1))
        p = predict(x, z, q2, 0)[sys.argv[1]][2]['1']; r = hat(sys.argv[1], s, t, y)
        print(sys.argv[1], 'delta', nstr(de, 3), 'x', nstr(x, 6), 'z', nstr(z, 6), 'F1/[(2/z) FT(W)] - 1 =', nstr(r['F1']/p*z/2-1, 4), ' F2/(2x F1)', nstr(r['F2']/(2*x*r['F1']), 12), flush=True)

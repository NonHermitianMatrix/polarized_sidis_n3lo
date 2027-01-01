# our_functions.py: evaluates the closed O(alpha_s^2) functions of results/alpha_s2/
# our_functions.py (2026-12-30): closed O(as^2) hats F1, F2 (detector_test/nlo2/hats_final) at (s, t, s23), Q = mu = 1: regular part and coefficients of L0, L1, delta per charge structure.
import re
from mpmath import mp, mpf, log, polylog, sqrt, pi, euler, zeta
import os; D = os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../results/alpha_s2/hats_alpha_s2_')
class K(tuple):                       # monomial key compared by identity: two monomials with the same numerical value (e.g. eq^2 and eq*eqp at eq = eqp = 1) stay two entries
    __hash__ = object.__hash__
    def __eq__(s, o): return s is o
def distinct(e):                      # wrap the keys '(monomial, power) :' of the inner associations; spin pairs (n, n) stay plain tuples
    st = []; marks = {}
    for j, c in enumerate(e):
        if c == '(': st.append(j)
        elif c == ')':
            b = st.pop(); k = e[j+1:j+4].lstrip()
            if k.startswith(':') and 'cPi' in e[b:j]: marks[b] = 'K('; marks[j] = '))'
    return ''.join((marks[j]+'(' if marks.get(j) == 'K(' else marks.get(j, c)) for j, c in enumerate(e))
class Hat:
    def __init__(s, ch):
        e = open(D + '%s.m' % ch).read().replace('\\\n', ''); e = re.sub(r'\s+', ' ', e); e = re.sub(r'"Form" -> "[^"]*",', '', e)
        st = []; e = re.sub(r'"[^"]*"', lambda m: (st.append(m.group(0)), '@%dS' % (len(st)-1))[1], e)
        e = e.replace('<|', '\x01').replace('|>', '\x02').replace('{', '(').replace('}', ')').replace('\x01', '{').replace('\x02', '}').replace('[', '(').replace(']', ')').replace('->', ':').replace('^', '**')
        e = re.sub(r'(?<![\w.@])(\d+)(?![\w.])', r'M(\1)', e); e = re.sub(r'@(\d+)S', lambda m: st[int(m.group(1))], e); s.code = compile(distinct(e.strip()), ch, 'eval')
    def __call__(s, S, t, y, pair=1, N=3, Nf=0, other=0, eq=1, eqp=0):   # returns {F1: {Regular, L0, L1, Delta}, F2: ..}
        S, t, y = mpf(S), mpf(t), mpf(y); Lam = sqrt((S+t)**2+4*y)
        def lg(a): return log(a) if a > 0 else log(abs(a))*mpf(1) if s.absok else 1/0
        env = {'K': K, 'M': mpf, 'Q': mpf(1), 's': S, 't': t, 's23': y, 'LG': log, 'LI': lambda n, a: polylog(int(n), a), 'Sqrt': sqrt, 'Log': log, 'cPi': +pi, 'cE': +euler, 'cL2': log(2), 'cZ3': zeta(3), 'SUNN': mpf(N), 'alphaS': mpf(1),
               'eq': mpf(eq), 'eq2': mpf(eq)**2, 'eqp': mpf(eqp), 'chargeSum': mpf(1), 'mu': mpf(1), 'mu2': mpf(1), 'B': mpf(1), 'Nf': mpf(Nf), 'otherChargeMoment': lambda *a: mpf(other), 'Lam': Lam}
        if S+t+Lam > 0 and Lam-S-t > 0: env['LP1'] = log((Lam+S+t)/(Lam-S-t))
        else: env['LP1'] = mpf(0)
        env['LP2'] = log((Lam+2+S+t)/(-Lam+2+S+t)); d = eval(s.code, env); u = (mpf(pair), mpf(pair)); r = {}
        for h in ('F1', 'F2'): r[h] = {k: sum((m[0]*Lam**int(m[1])*v for m, v in d[h][k].get(u, {}).items()), mpf(0)) for k in ('Regular', 'L0', 'L1', 'Delta')}
        return r

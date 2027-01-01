# check_sum_over_charges.py: q -> q' summed over the charge structures against the qq and q qbar functions
# check_sum_over_charges.py <hat518 file>: q -> q' summed over the three charge structures (r = 1) from the stored qq and qqbar hats.
# Diagrams with p and k1 on separate quark lines have two open colour traces, all other Nf^0 cm^0 diagrams one: opposite parity in N.
# In qq the even part of "1" also contains the closed-loop diagrams with weight (1 + cm1), (1 + cm2): subtract the cm1 and cm2 coefficients.
import re, sys
from mpmath import mp, mpf, matrix, lu_solve, nstr, pi
mp.dps = 40; t = re.sub(r'\s+', ' ', open(sys.argv[1]).read().replace('\\\n', '')); i0 = t.index('"hats" ->')
def expr(ch, r):
    i = t.index('"%s" -> <|' % ch, i0); i = t.index('"%s" -> ' % r, i)+8; d = 0; j = i
    while not (d == 0 and t[j] in ',|'): d += t[j] in '(['; d -= t[j] in ')]'; j += 1
    e = re.sub(r'`[\d.]*', '', t[i:j]).replace('*^', 'e').replace('^', '**').replace('[', '(').replace(']', ')')
    e = re.sub(r'(?<![\w.])(\d+\.?\d*(?:e-?\d+)?)(?![\w.])', r'M("\1")', e); return compile(re.sub(r'\*\*M\("(\d+)"\)', r'**\1', e), 'h', 'eval')
pw = list(range(-4, 5)); Ns = list(range(2, 11)); A = matrix([[mpf(N)**k for k in pw] for N in Ns]); res = {}
for ch, new in (('qq', 'qp'), ('qqbar', 'qpb')):
    for r in ('F1', 'F2'):
        c = expr(ch, r); v = lambda N, a, b: eval(c, dict(M=mpf, SUNN=mpf(N), Nf=mpf(0), cm1=mpf(a), cm2=mpf(b), Pi=pi))
        tab = {}
        for nm, h in (('1', lambda N: v(N, 0, 0)), ('cm1', lambda N: v(N, 1, 0)-v(N, 0, 0)), ('cm2', lambda N: v(N, 0, 1)-v(N, 0, 0))): tab[nm] = lu_solve(A, matrix([h(N) for N in Ns]))
        S = {k: tab['1'][i]-tab['cm1'][i]-tab['cm2'][i] for i, k in enumerate(pw) if k % 2 == 0}
        print(new, r, 'sum over charge structures at r = 1: N^k', {k: nstr(x, 14) for k, x in S.items()}, ' N=3:', nstr(sum(x*mpf(3)**k for k, x in S.items()), 14))
        print('    even powers in cm1, cm2:', [nstr(tab['cm1'][i], 5) for i, k in enumerate(pw) if k % 2 == 0], [nstr(tab['cm2'][i], 5) for i, k in enumerate(pw) if k % 2 == 0], 'odd:', [nstr(tab['cm2'][i], 5) for i, k in enumerate(pw) if k % 2])

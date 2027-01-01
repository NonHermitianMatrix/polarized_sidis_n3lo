# compare_with_numerical_integration.py: compares the closed form with the numerical integration of the same line
"""closed form (line_integral_closed_form.py) against the stored quadrature value, all orders and colour monomials"""
import sys, re, time
sys.argv, fn = sys.argv[:1], sys.argv[1]
import line_integral_closed_form as C
from mpmath import mp, mpf, mpc
import sympy as sp
C.mp.dps = 110; C.TOL = mpf(10)**-73
t0 = time.time(); res, TY, info = C.line(fn)
t = open(fn.replace('ctx/', 'ctst/').replace('dump/', 'ctl/').replace('_integrand.txt', '_numerical.m').replace('.txt', '.m')).read()
t = re.sub(r'\\\s*\n', '', t); t = re.sub(r'`-?[\d.]*', '', t); t = t.replace('*^', 'e').replace('\n', ' ')
S, N, a, b, I = sp.symbols('S N a b I')
def arr(name):
    i = t.index('"%s" -> {' % name)+len(name)+6; j = i; d = 0
    while True:
        d += (t[j] == '{')-(t[j] == '}'); j += 1
        if d == 0: break
    s = re.sub(r'(?<![\w.])(\d+\.\d*(?:e-?\d+)?)', r"F('\1')", t[i+1:j-1]).replace('^', '**').replace('SUNN', 'S').replace('Nf', 'N').replace('cm1', 'a').replace('cm2', 'b')
    v = eval('['+s+']', {'F': lambda x: sp.Float(x, 100), 'S': S, 'N': N, 'a': a, 'b': b, 'I': sp.I})
    return [{m: c for m, c in sp.Poly(sp.expand(x*S**8), S, N, a, b).terms()} for x in v]
def mx(ref, f):
    dm = big = mpf(0)
    for i, n in enumerate(range(-3, 2)):
        for m in set(ref[i]) | set(f):
            r = ref[i].get(m, 0); r = mpc(*[mpf(str(q)) for q in sp.sympify(r).as_real_imag()]); q = f.get(m, {}).get(n, mpf(0))
            dm = max(dm, abs(r-q)); big = max(big, abs(r))
    return dm, big
d, b_ = mx(arr('total'), res); d2, _ = mx(arr('w2'), TY)
print('%-28s total: diff %s of %s | omega_2: %s | words %d letters %d weight %d | %.0f s' % (fn.split('/')[-1][:-4], mp.nstr(d, 3), mp.nstr(b_, 4), mp.nstr(d2, 3), info['words'], info['letters'], info['maxw'], time.time()-t0), flush=True)
if __name__ == '__main__' and 'show' in __import__('os').environ:
    print({(m[0]-8,)+m[1:]: mp.nstr(q[0], 24) for m, q in res.items() if 0 in q})

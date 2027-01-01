# published_closed_terms.py: the published terms in closed form
# published_closed_terms.py (2026-12-31) <comp> [ncpu]: V and A terms of the published F_L of one component at x = 20/81, z = 323/405; GPLs by y206_gpl.
# Result: value with SU(3) colours as polynomial in nf (n = 0, 1, 2) and coefficient of every SIDISFrobInt[j,x,z] left symbolic.
import re, sys, pickle, time
from multiprocessing import Pool
from fractions import Fraction as Fr
from mpmath import mp, mpf, mpc, log, sqrt, pi, zeta
from polylogarithms import G
mp.dps = 30; base = '/path/to/workdir/detector_test/nnlo/cl3/pub/'; X, Z = mpf(20)/81, mpf(323)/405
class I0(tuple): pass
# numbers a + i0 b: (value, side)
class N:
    __slots__ = ('v', 'e')
    def __init__(s, v, e=0): s.v = mpc(v) if not isinstance(v, (mpf, mpc)) else v; s.e = e          # e = coefficient of i0 (complex number, first order)
    def __add__(s, o): o = n(o); return N(s.v+o.v, s.e+o.e)
    __radd__ = __add__
    def __sub__(s, o): o = n(o); return N(s.v-o.v, s.e-o.e)
    def __rsub__(s, o): return n(o)-s
    def __neg__(s): return N(-s.v, -s.e)
    def __mul__(s, o): o = n(o); return N(s.v*o.v, s.e*o.v+s.v*o.e)
    __rmul__ = __mul__
    def __truediv__(s, o): o = n(o); return N(s.v/o.v, s.e/o.v-s.v*o.e/o.v**2 if (s.e or o.e) else 0)
    def __rtruediv__(s, o): return n(o)/s
    def __pow__(s, k):
        k = n(k).v; v = s.v**k if k != mpf(1)/2 else sqrt(s.v); return N(v, k*v/s.v*s.e if s.e else 0)
def n(o): return o if isinstance(o, N) else N(mpf(o) if not isinstance(o, (mpc, mpf)) else o)
class Lin(dict): pass                                                                 # not used for numbers: coefficients of FrobInt come from repeated evaluation
words = {}
def key(l, y): return (tuple((mp.nstr(a.v, 25), (0 if not a.e else (1 if mpc(a.e).imag > 0 else -1))) for a in l), mp.nstr(y.v, 25), (0 if not y.e else (1 if mpc(y.e).imag > 0 else -1)))
def calc(k):
    ls, y, ys = k
    c = lambda t: mpc(complex(0)) if t == '0.0' else mpmathify(t)
    L = [(cv(a), s if s else -ys) for a, s in ls]; return G(L, cv(y))                  # y + i0 = all letters - i0
def cv(t): t = t.strip('()').replace(' ', ''); return mpc(mp.mpmathify(t))
mode = 'collect'; val = {}
def GPL(l, y):
    y = n(y); k = key([n(a) for a in l], y)
    if mode == 'collect': words[k] = 1; return N(mpf('0.7')+len(words)*mpf('1e-3'))
    return N(val[k])
def re_(a): return N(mpc(n(a).v).real)
def im_(a): return N(mpc(n(a).v).imag)
def conj(a): a = n(a); return N(mpc(a.v).conjugate(), -mpc(a.e).conjugate() if a.e else 0)
def lg(a):
    a = n(a); v = mpc(a.v)
    if v.imag == 0 and v.real < 0: s = mpc(a.e).imag; assert s != 0, 'log of a negative number without side'; return N(mpc(log(-v.real), pi if s > 0 else -pi))
    return N(log(a.v))
def load(c):
    t = re.sub(r'\s+|SIDIS`Private`|SIDIS`', '', open(base+'VA_%s.m' % c).read()); t = t.replace('<|"V"->', '').replace('|>', ''); V, A = t.split(',"A"->'); return V, A
def topy(e):
    e = re.sub(r'(?<![\w.])(\d+)(?![\w.])', r'M(\1)', e); return e.replace('{', '<').replace('}', '>').replace('[', '(').replace(']', ')').replace('<', '[').replace('>', ']').replace('^', '**')
F = {}
def Frob(*a): return F.get(int(n(a[0]).v.real), N(mpf(0)))
def ev(code, nf):
    env = {'M': lambda k: N(mpf(k)), 'GPL': GPL, 'Log': lg, 'Re': re_, 'Im': im_, 'Conjugate': conj, 'Zeta': lambda k: N(zeta(int(n(k).v.real))), 'Pi': N(+pi), 'I': N(mpc(0, 1)), 'i0': N(mpf(0), mpf(1)), 'xp': N(X), 'zp': N(Z), 'x': N(X), 'z': N(Z),
           'Sqrt': lambda a: n(a)**(mpf(1)/2), 'CF': N(mpf(4)/3), 'CA': N(mpf(3)), 'TF': N(mpf(1)/2), 'nf': N(mpf(nf)), 'NR': N(mpf(3)), 'dabc2': N(mpf(40)/9), 'SIDISFrobInt': Frob}
    return n(eval(code, env))
if __name__ == '__main__':
    sys.setrecursionlimit(100000); c = sys.argv[1]; nc = int(sys.argv[2]) if len(sys.argv) > 2 else 1; t = time.time(); V, A = load(c); labs = sorted({int(q) for q in re.findall(r'SIDISFrobInt\[(\d+),', V+A)})
    cV, cA = (compile(topy(q), c, 'eval') for q in (V, A)); ev(cV, 1); ev(cA, 1); print(c, 'words', len(words), 'weights', sorted({len(k[0]) for k in words}), 'arguments', len({k[1] for k in words}), 'with sides', sum(any(s for a, s in k[0]) or k[2] != 0 for k in words), round(time.time()-t), 's', flush=True)
    ks = list(words)
    with Pool(nc) as p: val = dict(zip(ks, p.map(calc, ks, chunksize=8)))
    mode = 'use'; print('GPLs done', round(time.time()-t), 's', flush=True); r = {'V': [ev(cV, k).v for k in (0, 1, 2)], 'A': [ev(cA, k).v for k in (0, 1, 2)], 'Aj': {}}
    for j in labs: F.clear(); F[j] = N(mpf(1)); r['Aj'][j] = [ev(cA, k).v-r['A'][k] for k in (0, 1, 2)]
    pickle.dump(r, open(base+'VAnum_%s.pkl' % c, 'wb')); print('V', [mp.nstr(q, 15) for q in r['V']], 'A without coupled functions', [mp.nstr(q, 15) for q in r['A']], 'coupled labels', len(labs), round(time.time()-t), 's')

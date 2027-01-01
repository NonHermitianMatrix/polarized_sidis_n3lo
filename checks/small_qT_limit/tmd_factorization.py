# tmd_factorization.py: prediction at small transverse momentum from the published TMD functions
# tmd_factorization.py (2026-12-27, second version: H[2,..] = H[0,1,..] as in the source files; tmd_factorization.py read an index 2 as -1): leading-power prediction of the hats at small transverse momentum from TMD factorization.
# W(b; x, z) = H(Q) sum_f e_f^2 f_{f<-a}(x, b) g_{b<-f}(z, b/z), TMD PDFs and FFs of arXiv:2012.03256 (anc/TMDPDF.m, TMDFF.m,
# soft function included, as = alpha_s/(4 pi)), Q = mu = 1 (Lh = 0), Lp = ln(b^2 mu^2/b0^2) with b conjugate to q_T = k_T/z.
# For x, z < 1 every delta(1-x), delta(1-z) term drops, so only orders i, j >= 1 on both sides contribute.
import re
from mpmath import mp, mpf, log, pi, zeta, gamma, euler, exp, taylor
mp.dps = 60
ANC = __import__('os').environ.get('PUBLISHED_DIR', '/path/to/published')+'/lyzz_2012.03256/src/anc/'
NT = 260
class HPL:                       # H[w; x] as sum_j ln^j(x) sum_n a[j][n] x^n, x < 1
    def __init__(s, x): s.x = mpf(x); s.c = {}; s.v = {}
    def ser(s, w):
        if w in s.c: return s.c[w]
        if all(a == 0 for a in w):
            r = [[mpf(0)]*NT for _ in range(len(w)+1)]; f = mpf(1)
            for k in range(1, len(w)+1): f *= k
            r[len(w)][0] = 1/f
        else:
            g = s.ser(w[1:]); a = w[0]; r = [[mpf(0)]*NT for _ in range(len(g)+1)]
            for j, cf in enumerate(g):
                if a == 0: h = cf; sh = 0          # f0 = 1/x : x^(n-1)
                else:                              # f1 = 1/(1-x), f-1 = 1/(1+x)
                    h = []; acc = mpf(0)
                    for n in range(NT): acc = cf[n] + (acc if a == 1 else -acc); h.append(acc)
                    sh = 1
                for n in range(NT-1):
                    if h[n] == 0: continue
                    m = n + sh
                    if m == 0: r[j+1][0] += h[n]/(j+1); continue
                    # int x^(m-1) ln^j x = x^m sum_i (-1)^i j!/(j-i)! ln^(j-i) / m^(i+1)
                    t = h[n]/m
                    for i in range(j+1):
                        r[j-i][m] += t; t *= -mpf(j-i)/m
        s.c[w] = r; return r
    def __call__(s, *w):
        w = tuple(b for a in w for b in ((0,)*(abs(int(a))-1) + ((1 if a > 0 else -1),) if a != 0 else (0,)))   # compressed notation of the files: 2 = 0,1 ; -2 = 0,-1 ; 3 = 0,0,1
        if w not in s.v:
            L = log(s.x); s.v[w] = sum(L**j*sum(c*s.x**n for n, c in enumerate(cf) if c) for j, cf in enumerate(s.ser(w)))
        return s.v[w]
class P:                         # polynomial in (as, Lp), as <= 2, as dict
    def __init__(s, d): s.d = {k: v for k, v in d.items() if k[0] <= 2}
    @staticmethod
    def c(o): return o if isinstance(o, P) else P({(0, 0): mpf(o)})
    def __add__(s, o):
        d = dict(s.d)
        for k, v in P.c(o).d.items(): d[k] = d.get(k, 0) + v
        return P(d)
    __radd__ = __add__
    def __neg__(s): return P({k: -v for k, v in s.d.items()})
    def __sub__(s, o): return s + (-P.c(o))
    def __rsub__(s, o): return P.c(o) - s
    def __mul__(s, o):
        d = {}
        for k, v in s.d.items():
            for q, w in P.c(o).d.items(): d[(k[0]+q[0], k[1]+q[1])] = d.get((k[0]+q[0], k[1]+q[1]), 0) + v*w
        return P(d)
    __rmul__ = __mul__
    def __truediv__(s, o): return s*(1/mpf(o))
    def __pow__(s, n):
        r = P.c(1)
        for _ in range(int(n)): r = r*s
        return r
class Plus:
    def __init__(s, x): s.x = x
def load(fn, name, var, x, nf, N=3):
    t = open(ANC + fn).read(); H = HPL(x); x = mpf(x); out = {}
    CF = (mpf(N)**2-1)/(2*N)
    env = {'H': lambda *a: H(*a[:-1]), 'delta': lambda a: mpf(0), 'plusD': lambda n, a: log(a)**int(n)/a, 'zeta': lambda n: zeta(int(n)), 'M': mpf,
           'CA': mpf(N), 'CF': CF, 'TF': mpf(1)/2, 'Nf': mpf(nf), 'Lh': mpf(0), 'Pi': pi, 'dabc2': mpf(N*N-1)*(N*N-4)/N, 'nc': mpf(N),
           'as_': P({(1, 0): mpf(1)}), 'Lp': P({(0, 1): mpf(1)}), var: x}
    parts = re.split(name + r'\["(\w+)"\]\s*=', t)
    for k, e in zip(parts[1::2], parts[2::2]):
        e = e.strip().rstrip(';').replace('\n', ' ').replace('[', '(').replace(']', ')').replace('^', '**')
        e = re.sub(r'\bas\b', 'as_', e); e = re.sub(r'(?<![\w.])(\d+)(?![\w.])', r'M(\1)', e)
        out[k] = eval(e, env)
    return out
def split(p):                    # -> {order: {Lp power: coefficient}}
    r = {1: {}, 2: {}}
    for (a, l), v in p.d.items():
        if a in r: r[a][l] = r[a].get(l, 0) + v
    return r
def ftcoef(nmax):                # L^n -> (1/(pi q^2)) sum_j c[n][j] ln^j(mu^2/q^2)
    f = lambda e: -e*exp(2*euler*e)*gamma(1+e)/gamma(1-e)
    t = taylor(f, 0, nmax); fac = [mpf(1)]
    for k in range(1, nmax+1): fac.append(fac[-1]*k)
    return [[fac[n]*t[n-j]/fac[j] for j in range(n+1)] for n in range(nmax+1)]
FT = ftcoef(8)
def ft(poly, q2): L = log(1/mpf(q2)); return sum(c*sum(FT[n][j]*L**j for j in range(n+1)) for n, c in poly.items())/(pi*q2)
def mul(a, b):
    r = {}
    for i, u in a.items():
        for j, v in b.items(): r[i+j] = r.get(i+j, 0) + u*v
    return r
def lin(*ts):
    r = {}
    for c, p in ts:
        for k, v in p.items(): r[k] = r.get(k, 0) + c*v
    return r
def predict(x, z, q2, nf, N=3):  # hat F1 = (2/z) * value, F2 = 2 x F1; {channel: {order: {monomial: value of FT W in units of alpha_s^order}}}
    f = {k: split(v) for k, v in load('TMDPDF.m', 'TMDpdf', 'x', x, nf, N).items()}; g = {k: split(v) for k, v in load('TMDFF.m', 'TMDFF', 'z', z, nf, N).items()}
    H1 = (mpf(N)**2-1)/(2*N)*(-16 + 2*zeta(2)); a = 1/(4*pi); o = {}
    def add(ch, mon, F, G):
        o2 = mul(f[F][1], g[G][1]); o3 = lin((1, mul(f[F][1], g[G][2])), (1, mul(f[F][2], g[G][1])), (H1, o2))
        for n, p in ((2, o2), (3, o3)):
            v = ft(p, q2)*a**n if p else mpf(0); d = o.setdefault(ch, {}).setdefault(n, {}); d[mon] = d.get(mon, 0) + v
    add('qq', '1', 'qq', 'qq')
    add('qqbar', '1', 'qq', 'qbq'); add('qqbar', '1', 'qqb', 'qq')
    # channel names as in the notes: first letter incoming parton, second detected parton (qg: quark in, gluon detected)
    add('qg', '1', 'qq', 'gq'); add('qg', '1', 'qqb', 'gq'); add('qg', 'cm2', 'qqp', 'gq'); add('qg', 'cm2', 'qqbp', 'gq')
    add('gq', '1', 'qg', 'qq'); add('gq', '1', 'qg', 'qbq'); add('gq', 'cm2', 'qg', 'qpq'); add('gq', 'cm2', 'qg', 'qbpq')
    for m in ('1', 'cm2'): add('gg', m, 'qg', 'gq'); add('gg', m, 'qg', 'gq')
    return o

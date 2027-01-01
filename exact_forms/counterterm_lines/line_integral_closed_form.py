# line_integral_closed_form.py: the closed form of one line integral in logarithms, Li2 and Li3
"""Closed form of one counterterm line integral (2026-12-31).

  L = Int_{x0}^1 dv [r(v) + A/(1-v)_+ + B delta(1-v)] w(v) omega_2(line(v)),   y = v - x0,  Y = 1 - x0.

Input: ../ct_exact/dump/<line>.txt = coefficients K_j(y) of the one-loop cut functions C_j, exact rational functions of y.
Every C_j is a rational prefactor times a pure function (words of weight <= 2); after partial fractions every term is
  Int_0^X dx (x - a)^(-m) G(w; x)   or   Int_0^X dx x^n G(w; x),
which the rules below reduce to Goncharov polylogarithms G(a_1, .., a_n; X) of weight <= 3.  No numerical integration.
  G1 (bubble) and G2 (two massless corners): x = y, X = Y.
  G3 (one massive corner, root r^2 = Q(y), Q(0) = c0^2): r = c0 + y zeta, x = zeta - zeta(y=0).
Numbers (letters, residues, words) are formed only at the end with WP digits.
usage: line_integral_closed_form.py <line file> [WP]
"""
import sys
from fractions import Fraction as Q
from math import gcd
from functools import lru_cache
import sympy as sp
from mpmath import mp, mpf, mpc, log, polyroots, euler, pi, zeta

mp.dps = int(sys.argv[2]) if len(sys.argv) > 2 and __name__ == '__main__' else 160
DBG = False
TOL = mpf(10)**(-mp.dps*2//3)
num = lambda q: mpf(q.numerator)/q.denominator if isinstance(q, Q) else mp.mpmathify(q)

# ---------------------------------------------------------------- polynomials in one variable over Q (lists, lowest first)
def trim(p):
    p = list(p)
    while p and p[-1] == 0: p.pop()
    return p
def pmul(a, b):
    if not a or not b: return []
    r = [Q(0)]*(len(a)+len(b)-1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b): r[i+j] += x*y
    return trim(r)
def padd(a, b, c=1):
    n = max(len(a), len(b)); return trim([(a[i] if i < len(a) else 0)+c*(b[i] if i < len(b) else 0) for i in range(n)])
def ppow(a, n):
    r = [Q(1)]
    for _ in range(n): r = pmul(r, a)
    return r
def pev(p, x):
    r = 0
    for c in reversed(p): r = r*x+(num(c) if not isinstance(x, Q) else c)
    return r
_z = sp.Symbol('z')
@lru_cache(None)
def _fac(p):
    c, fl = sp.factor_list(sp.Poly([sp.Rational(c.numerator, c.denominator) for c in reversed(p)], _z))
    out = [(tuple(Q(int(sp.Rational(k).p), int(sp.Rational(k).q)) for k in reversed(f.all_coeffs())), m) for f, m in fl]
    return Q(int(sp.Rational(c).p), int(sp.Rational(c).q)), out
def factor(p): return _fac(tuple(p))

class Rat:
    """rational function: numerator polynomial, constant and factor dictionary {irreducible polynomial: power} of the denominator"""
    def __init__(s, n, d=None): s.n = trim(n); s.d = dict(d or {})
    @staticmethod
    def make(n, den):
        c, fl = factor(trim(den)); return Rat([x/c for x in n], {f: m for f, m in fl if len(f) > 1})
    def __mul__(s, o):
        d = dict(s.d)
        for f, m in o.d.items(): d[f] = d.get(f, 0)+m
        return Rat(pmul(s.n, o.n), d)
    def __add__(s, o):
        d = {f: max(s.d.get(f, 0), o.d.get(f, 0)) for f in set(s.d) | set(o.d)}
        def lift(r):
            n = r.n
            for f, m in d.items(): n = pmul(n, ppow(list(f), m-r.d.get(f, 0)))
            return n
        return Rat(padd(lift(s), lift(o)), d)
    def scale(s, c): return Rat([x*c for x in s.n], s.d)
    def inv(s):
        den = [Q(1)]
        for f, m in s.d.items(): den = pmul(den, ppow(list(f), m))
        return Rat.make(den, s.n)
    def __call__(s, x):
        r = pev(s.n, x)
        for f, m in s.d.items(): r = r/pev(list(f), x)**m
        return r
    def sub(s, P, S):
        """argument -> P(x)/S(x)"""
        def h(p, n):  # S^n p(P/S)
            r = []
            for k, c in enumerate(p): r = padd(r, [c*x for x in pmul(ppow(P, k), ppow(S, n-k))])
            return r
        dn = max(len(s.n)-1, 0); out = Rat(h(s.n, dn)); e = -dn
        for f, m in s.d.items():
            for _ in range(m): out = out*Rat.make([Q(1)], h(list(f), len(f)-1))
            e += m*(len(f)-1)
        return out*(Rat(ppow(S, e)) if e >= 0 else Rat.make([Q(1)], ppow(S, -e)))

# ---------------------------------------------------------------- letters: numbers, identified up to TOL
LET = [mpf(0)]
def letter(v):
    for i, u in enumerate(LET):
        if abs(u-v) < TOL: return i
    LET.append(mp.mpmathify(v)); return len(LET)-1
@lru_cache(None)
def roots(f):
    if len(f) == 2: return [letter(num(-f[0]/f[1]))]
    if len(f) == 3:
        a, b, c = [num(x) for x in reversed(f)]; q = mp.sqrt(b*b-4*a*c); return [letter((-b+q)/(2*a)), letter((-b-q)/(2*a))]
    return [letter(z) for z in polyroots([num(x) for x in reversed(f)], maxsteps=500, extraprec=2*mp.prec)]

def parfrac(r):
    """[(letter, m, coefficient)], polynomial part"""
    n = [num(x) for x in r.n]; poles = []; lead = mpf(1)
    for f, m in r.d.items():
        lead *= num(f[-1])**m
        poles += [(a, m) for a in roots(f)]
    out = []
    for i, (a, m) in enumerate(poles):
        A = LET[a]; ser = [mpf(0)]*m; p = list(n)
        for k in range(m):                       # Taylor coefficients of the numerator at A (repeated synthetic division)
            b = 0
            for j in range(len(p)-1, -1, -1): b = b*A+p[j]; p[j] = b
            ser[k] = p[0] if p else mpf(0); p = p[1:]
        for j, (b, mb) in enumerate(poles):
            if j != i:
                D = A-LET[b]
                for _ in range(mb):              # divide by (D + delta)
                    prev = 0
                    for k in range(m): prev = (ser[k]-prev)/D; ser[k] = prev
        out += [(a, m-k, ser[k]/lead) for k in range(m)]
    deg = sum(m for _, m in poles); pol = []
    if len(n) > deg:
        den = [mpf(1)]
        for a, m in poles:
            for _ in range(m): den = [(den[i-1] if i else 0)-LET[a]*(den[i] if i < len(den) else 0) for i in range(len(den)+1)]
        rem = list(n); pol = [mpf(0)]*(len(n)-deg)
        for k in range(len(n)-deg-1, -1, -1):
            c = rem[k+deg]; pol[k] = c/lead
            for i in range(deg+1): rem[k+i] -= c*den[i]
    return out, pol

# ---------------------------------------------------------------- words {tuple of letters: coefficient}
def acc(d, k, v): d[k] = d.get(k, 0)+v
@lru_cache(None)
def shuf(a, b):
    if not a: return (b,)
    if not b: return (a,)
    return tuple((a[0],)+w for w in shuf(a[1:], b))+tuple((b[0],)+w for w in shuf(a, b[1:]))
def wmul(f, g):
    r = {}
    for a, x in f.items():
        for b, y in g.items():
            for w in shuf(a, b): acc(r, w, x*y)
    return r
def wadd(f, g, c=1):
    r = dict(f)
    for k, v in g.items(): acc(r, k, c*v)
    return r
def smul(F, G, n):                               # series in eps: {order: words}
    r = {}
    for i, f in F.items():
        for j, g in G.items():
            if i+j <= n: r[i+j] = wadd(r.get(i+j, {}), wmul(f, g))
    return r
def sexp(f, c, n):                               # exp(c eps f)
    r = {0: {(): 1}}; p = {(): 1}
    for k in range(1, n+1): p = {w: v*mpf(c)/k for w, v in wmul(p, f).items()}; r[k] = p
    return r
def dlog(r):                                     # [(letter, multiplicity)] of dlog r
    return [(a, m) for f, m in factor(r.n)[1] if len(f) > 1 for a in roots(f)]+[(a, -m) for f, m in r.d.items() for a in roots(f)]
def lnw(r):                                      # log r(x) in words, r(0) finite and nonzero
    d = {}
    for a, m in dlog(r): acc(d, (a,), m)
    d = {k: v for k, v in d.items() if v}; d[()] = log(r(mpf(0))); return d

# ---------------------------------------------------------------- integration rules
class Int:
    """FP Int_0^X dx (elementary rational) G(w; x), result {word: coefficient} at X"""
    def __init__(s, X): s.X = X; s.memo = {}
    def tay(s, w, n):                            # coefficient of x^n log^0 of G(w; x)
        key = ('t', w, n)
        if key not in s.memo: s.memo[key] = frob(w, n)[0][n]
        return s.memo[key]
    def pole(s, a, m, w):
        if m == 1: return {(a,)+w: mpf(1)}
        key = (a, m, w)
        if key in s.memo: return s.memo[key]
        A = LET[a]; r = {w: (s.X-A)**(1-m)/(1-m)}
        acc(r, (), -(s.tay(w, m-1) if a == 0 else (-A)**(1-m) if not w else 0)/(1-m))
        if w:
            b, B, v, n = w[0], LET[w[0]], w[1:], m-1   # - 1/(1-m) Int (x-a)^(-n)/(x-b) G(v)
            if a == b: r = wadd(r, s.pole(a, n+1, v), mpf(1)/n)
            else:
                r = wadd(r, s.pole(b, 1, v), (B-A)**(-n)/n)
                for i in range(1, n+1): r = wadd(r, s.pole(a, i, v), -(B-A)**(i-n-1)/n)
        s.memo[key] = r; return r
    def power(s, n, w):
        key = ('p', n, w)
        if key in s.memo: return s.memo[key]
        r = {w: s.X**(n+1)/(n+1)}
        if w:
            B, v = LET[w[0]], w[1:]
            for i in range(n+1): r = wadd(r, s.power(i, v), -B**(n-i)/(n+1))
            if w[0]: r = wadd(r, s.pole(w[0], 1, v), -B**(n+1)/(n+1))
        s.memo[key] = r; return r
    def __call__(s, pf, f):
        r = {}
        for w, c in f.items():
            if c == 0: continue
            for a, m, k in pf[0]: r = wadd(r, s.pole(a, m, w), k*c)
            for n, k in enumerate(pf[1]): r = wadd(r, s.power(n, w), k*c)
        return r
def res0(pf, f, tay):                            # Res_{x=0} of rational * words (words analytic at 0)
    return sum(k*c*tay(w, m-1) for w, c in f.items() for a, m, k in pf[0] if a == 0)

# ---------------------------------------------------------------- numerical values of words
def frob(w, K):
    """G(w; x) = Sum_j log^j(x) Sum_k f[j][k] x^k"""
    f = [[mpf(1)]+[mpf(0)]*K]
    for a in reversed(w): f = frob_step(f, LET[a] if a else None, K)
    return f
def frob_step(h, A, K):
    J = len(h)
    if A is None: u = h
    else:                                        # u = x h/(x - A)
        u = []
        for g in h:
            q = [mpf(0)]*(K+1)
            for k in range(1, K+1): q[k] = (q[k-1]-g[k-1])/A
            u.append(q)
    f = [[mpf(0)]*(K+1) for _ in range(J+1)]     # k f_j + (j+1) f_{j+1} = u_j
    for j in range(J):
        if u[j][0] != 0: f[j+1][0] = u[j][0]/(j+1)
    for k in range(1, K+1):
        for j in range(J-1, -1, -1): f[j][k] = (u[j][k]-(j+1)*f[j+1][k])/k
    while len(f) > 1 and all(x == 0 for x in f[-1]): f.pop()
    return f
def halfval(words, lets, X, lx):
    """values at X of all words (letters = indices into lets, 0 = zero letter), log x -> lx at X; path from 0"""
    ws = sorted({w[k:] for w in words for k in range(len(w)+1)}, key=len)
    used = [lets[i] for i in {i for w in ws for i in w}]; nz = [abs(l) for l in used if abs(l) > TOL]
    if any(abs(mp.im(l)) < TOL and TOL < mp.re(l) < X for l in used): raise ValueError("letter on the path")
    x = min([X]+[r/2 for r in nz]); wp = mp.dps
    K = int(wp*log(10)/log(min(nz)/x))+10 if nz else 5
    F = {(): [[mpf(1)]+[mpf(0)]*K]}; xp = [mpf(1)]; L = lx+log(x/X)
    for k in range(K): xp.append(xp[-1]*x)
    V = {}
    for w in ws:
        if w: F[w] = frob_step(F[w[1:]], None if abs(lets[w[0]]) < TOL else lets[w[0]], K)
        V[w] = sum(L**j*mp.fdot(g, xp) for j, g in enumerate(F[w]))
    while x < X:
        rad = min(abs(l-x) for l in used); d = min(rad/2, X-x); K = int(wp*log(10)/log(rad/d))+10
        dp = [mpf(1)]
        for k in range(K): dp.append(dp[-1]*d)
        S = {(): [mpf(1)]+[mpf(0)]*K}
        for w in ws:
            if not w: continue
            h = S[w[1:]]; D = x-lets[w[0]]; g = [V[w]]; q = mpf(0)
            for k in range(K): q = (h[k]-q)/D; g.append(q/(k+1))
            S[w] = g
        for w in ws: V[w] = mp.fdot(S[w], dp)
        x = X if d == X-x else x+d
    return V
def values(words, X):
    """G(w; X), a leading letter X shuffle-regularized with G(X; X) = 0; path split at X/2, upper half reversed"""
    words = [w for w in words]; hX = X/2
    lo = halfval(words, LET, hX, log(hX))
    rl = [X-l for l in LET]
    up = halfval([tuple(reversed(w[:k])) for w in words for k in range(len(w)+1)], rl, hX, log(mpf(1)/2))
    return {w: sum((-1)**k*up[tuple(reversed(w[:k]))]*lo[w[k:]] for k in range(len(w)+1)) for w in words}
def evalw(f, X):
    v = values([w for w in f if w], X) if any(f) else {}; return sum(c*(v[w] if w else 1) for w, c in f.items())

# ---------------------------------------------------------------- the pure functions of the one-massive-corner cuts
def lib_words(kind, n):
    """pure functions as words in the letters 'p','m' (t+,t-), 'o' (= t0), '1'; {order: {word: c}} up to eps^n"""
    from itertools import product
    E = lambda lt, N: {j: {w: Q(1)*(-2)**w.count('1') for w in product(lt, repeat=j)} for j in range(N+1)}
    r = {}
    if kind == 'tri':
        for j, f in E('pm1', n).items(): r[j] = {**{('p',)+w: c for w, c in f.items()}, **{('m',)+w: -c for w, c in f.items()}}
        return r
    for j, f in E('pm', n+1).items(): r[j-1] = {w: -c/2 for w, c in f.items()}
    for j, f in E('pm1', n).items():
        for w, c in f.items(): acc(r[j], ('o',)+w, c); acc(r[j], ('1',)+w, -c)
    return r

def fibre(ws, L, memo, x0lim):
    """G(ws; 1) with letters L[.] = Rat in x  ->  words in x by the total differential, boundary value at x = 0"""
    if ws in memo: return memo[ws]
    if not ws: return {(): mpf(1)}
    out = {(): x0lim(ws)}; ext = ('1',)+ws+('0',)
    for i in range(1, len(ws)+1):
        terms = {}
        for nb, sg in ((ext[i-1], 1), (ext[i+1], -1)):
            D = L[nb]+L[ext[i]].scale(-1)
            if D.n:
                for a, m in dlog(D): acc(terms, a, sg*m)
        terms = {a: m for a, m in terms.items() if m}
        if terms:
            sub = fibre(ws[:i-1]+ws[i:], L, memo, x0lim)
            for a, m in terms.items():
                for w, c in sub.items(): acc(out, (a,)+w, m*c)
    memo[ws] = out; return out

# ---------------------------------------------------------------- kinematics (corner data as notes item 242(k))
V8 = [(0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, -1), (1, 1, 0), (1, 0, -1), (0, 1, -1), (1, 1, -1)]
def one(p): return Rat([Q(c) for c in p])
def dotg(k, a, b):
    s, t, m = k; h = Q(1, 2); c = lambda x: one([x])
    pq, pk, qk = (c(1)+s).scale(h), (c(1)+s+m.scale(-1)+t).scale(h), (c(1)+t).scale(-h)
    r = c(-a[1]*b[1])
    for x, y, g in ((0, 1, pq), (0, 2, pk), (1, 2, qk)): r = r+g.scale(a[x]*b[y]+a[y]*b[x])
    return simp(r)
def simp(r):                                     # cancel common factors
    n = r.n; d = dict(r.d)
    for f in list(d):
        while d.get(f) and n:
            q, rem = divp(n, list(f))
            if rem: break
            n = q; d[f] -= 1
            if not d[f]: del d[f]
    return Rat(n, d)
def divp(a, b):
    a = list(a); q = [Q(0)]*max(len(a)-len(b)+1, 0)
    for k in range(len(q)-1, -1, -1):
        c = a[k+len(b)-1]/b[-1]; q[k] = c
        for i in range(len(b)): a[k+i] -= c*b[i]
    return trim(q), trim(a)
def corner(i, k):
    X, P = V8[i-1], V8[7]; PX = tuple(u-v for u, v in zip(P, X))
    X2, P2, XP = dotg(k, X, X), dotg(k, PX, PX), dotg(k, X, P)
    return simp((X2+P2+k[2].scale(-1)).scale(Q(1, 2))), simp(XP*XP+(k[2]*X2).scale(-1)), not (X2*P2).n
def bbc(i, j, k): return simp(dotg(k, V8[i-1], V8[7])*dotg(k, V8[j-1], V8[7])+(k[2]*dotg(k, V8[i-1], V8[j-1])).scale(-1))

def prefser(ln, s, t, m, n):
    """9 e^(gamma eps) Gamma(1-eps)/Gamma(2-2eps) (m-t)^(-eps) or s^(-eps), series"""
    # log Gamma(1-e) = gamma e + Sum zeta(k) e^k/k ; Gamma(2-2e) = (1-2e) Gamma(1-2e)
    l = [mpf(0)]*(n+1); l[1] = -log(num(m-t) if ln == 'in' else num(s))+2+euler+euler-2*euler
    for k in range(2, n+1): l[k] = zeta(k)*(1-mpf(2)**k)/k+mpf(2)**k/k
    r = [mpf(9)]+[mpf(0)]*n
    for k in range(1, n+1): r[k] = sum(j*l[j]*r[k-j] for j in range(1, k+1))/k
    return {k: {(): r[k]} for k in range(n+1)}

# ================================================================= one line
def line(fn, verbose=True):
    d = eval(open(fn).read(), {'Q': Q}); s, t, m = [Q(x) for x in d['point']]; ln = d['line']; x0 = Q(d['x0']); Y = 1-x0; YN = num(Y)
    v = one([x0, 1]); iv = v.inv(); c = lambda x: one([x])
    if ln == 'in': kin = (v.scale(s+1)+c(-1), c(t), v.scale(m-t)+c(t)); lvC = 0
    else: kin = (c(s), iv.scale(t+1)+c(-1), c(s)+iv.scale(-(s-m))); lvC = 3
    e = d['wexp'] if 'wexp' in d else (0 if d['proj'] == 'G' else -2)-1 if ln == 'in' else -2
    wr = Rat([Q(1)], {})
    for _ in range(-e): wr = wr*iv
    kern = d['kern']; sun = kern == 'g<-g'       # colour C_A of the g<-g kernel: r, A carry one power of SUNN, B = b0
    A = {'u<-u': 2, 'g<-g': 4}.get(kern, 0)
    kr = {'u<-u': v.scale(-1)+c(-1), 'g<-u': iv.scale(2)+c(-2)+v, 'u<-g': c(1)+v.scale(-2)+(v*v).scale(2),
          'g<-g': (iv+c(-2)+v+(v*v).scale(-1)).scale(4)}.get(kern)
    if 'reg' in d: kr, A, sun = Rat.make([Q(x) for x in d['reg'][0]], [Q(x) for x in d['reg'][1]]), Q(d['A']), bool(d['sun'])   # kernel from the export (x530)
    ker = kr+Rat.make([Q(A)], [Y, Q(-1)]) if A else kr
    rat = {}
    for key, ser in d['K'].items():
        rat[key] = [{mo: Rat.make([Q(x) for x in nd[0]], [Q(x) for x in nd[1]]) for mo, nd in o.items()} for o in ser]
    monos = sorted({mo for ser in rat.values() for o in ser for mo in o})
    sg = lambda r: 1 if r(YN/2) > 0 else -1
    P0 = prefser(ln, s, t, m, 6); lnv = lnw(v); EV = sexp(lnv, lvC, 4); LY = {(0,): mpf(1)}
    total = {mo: {n: mpc(0) for n in range(-3, 2)} for mo in monos}; TY = {mo: {n: mpc(0) for n in range(-3, 2)} for mo in monos}
    words = {}; nwords = 0
    groups = []                                  # (name, a, key, rational prefactor in y, pure function series in words of y)
    g3 = []
    for key in rat:
        xs = [i for i in key if i not in (1, 8)]; cd = {i: corner(i, kin) for i in xs}
        if not xs: groups.append(('G1', 1, key, c(1), {0: {(): mpf(1)}})); continue
        if len(xs) == 2 and all(cd[i][2] for i in xs):
            aX, aY = cd[xs[0]][0], cd[xs[1]][0]; sx, sy = sg(aX), sg(aY); cc = simp((aX*aY+bbc(xs[0], xs[1], kin).scale(-1)).scale(sx*sy))
            w = simp(c(1)+((aX*aY).scale(-2*sx*sy))*cc.inv()); pre = cc.inv().scale(-sx*sy)
            def li(k, u):
                if k == 1: return {a: -b for a, b in lnw(simp(c(1)+u.scale(-1))).items() if a}
                r = {}
                for a, mu in dlog(u):
                    for q, b in li(k-1, u).items(): acc(r, (a,)+q, mu*b)
                return r
            if w.n[0] == 0:                      # w(0) = 0:  pre (1-2eps)/eps (1 - Sum eps^k Li_k(w))
                groups.append(('G2', 1, key, pre, {-1: {(): mpf(1)}, 0: li(1, w) and {a: -b for a, b in li(1, w).items()}, **{k-1: {a: -b for a, b in li(k, w).items()} for k in (2, 3)}}))
            else:                                # w(0) = infinity
                iw = simp(w.inv()); groups.append(('G2h', 1, key, pre, {k: {a: -(-1)**k*b for a, b in li(k+1, iw).items()} for k in range(3)}))
                L = lnw(simp((w*one([0, 1])).scale(-1))); E = sexp(L, 1, 5); gg = {0: {(): mpf(1)}, 2: {(): pi**2/6}, 4: {(): 7*pi**4/360}}
                groups.append(('G2s', 2, key, pre, {k-1: f for k, f in smul(E, gg, 5).items()}))
        else: g3.append((key, xs, cd))
    IY = Int(YN); om = {-1+k: {(): mpf(q)} for k, q in ((1, 1), (2, -2))}   # (1 - 2 eps)
    finite = {mo: {} for mo in monos}
    def treat(groups, IX, fac, lreg, pfker, Xend):
        """add main integral and -Res/(a eps) of the groups; fac = weight * kernel (Rat in x)"""
        for name, a, key, pre, pure in groups:
            f = smul(smul(pure, om if name[:2] != 'G1' else {0: {(): mpf(1)}}, 6), smul(P0, pfker, 6), 6)
            f1 = smul(f, sexp(LY, -a, 5), 6)
            for mo in monos:
                for ik, o in enumerate(rat[key]):
                    if mo not in o or not o[mo].n: continue
                    R = simp(conv(o[mo])*pre); pf = parfrac(simp(R*fac)); k = ik-1; RY = R(Xend)*num(1)*fac0(Xend)
                    for n in range(-3, 2):
                        if n-k in f1:
                            finite[mo].setdefault((n, id(IX)), {}); finite[mo][(n, id(IX))] = wadd(finite[mo][(n, id(IX))], IX(pf, f1[n-k]))
                    for n in range(-3, 2):
                        if n+1-k in f: total[mo][n] -= res0(pf, f[n+1-k], IX.tay)/a
                        if n-k in f1: TT.setdefault((mo, n), []).append((RY, f1[n-k], IX))
    TT = {}
    conv = lambda r: r; fac0 = lambda x: wr(x)
    treat(groups, IY, wr*ker, None, EV, YN)
    info = {}
    X3 = None
    if g3:
        dv = one([1]) if ln == 'in' else v
        b2 = [cd[i][1] for _, xs, cd in g3 for i in xs if not cd[i][2]][0]; Qy = simp(b2*dv*dv); assert not Qy.d and len(Qy.n) == 3
        q0, q1, q2 = Qy.n; c0 = Q(sp.sqrt(sp.Rational(q0.numerator, q0.denominator)).p, sp.sqrt(sp.Rational(q0.numerator, q0.denominator)).q); assert c0*c0 == q0
        ze = q1/(2*c0); zY = (mp.sqrt(pev(Qy.n, YN))-num(c0))/YN; o = 1 if zY > num(ze) else -1; X3 = o*(zY-num(ze))
        # zeta = ze + o x ; y = (2 c0 zeta - q1)/(q2 - zeta^2)
        P = [Q(0), 2*c0*o]; S = padd([q2-ze*ze, -2*ze*o], [Q(0), Q(0), Q(1)], -1)
        yx = simp(Rat.make(P, S)); conv = lambda r: simp(r.sub(P, S))
        jac = simp(Rat.make(padd(pmul([Q(i)*x for i, x in enumerate(P)][1:], S), pmul(P, [Q(i)*x for i, x in enumerate(S)][1:]), -1), pmul(S, S)))
        rx = simp((c(c0)+yx*one([ze, o]))*conv(dv).inv())     # the root b
        I3 = Int(X3); lr = lnw(simp(yx*Rat.make([Q(1)], [Q(0), Q(1)])))
        EV3 = smul(sexp(lnw(conv(v)), lvC, 4), sexp(lr, -1, 4), 4)
        gl = []
        for key, xs, cd in g3:
            if len(xs) == 1:
                a = cd[xs[0]][0]; g = sg(a); a = conv(a.scale(g)); lib = lib_words('tri', 2); pre = rx.inv().scale(Q(g, 2)); L = {}
            else:
                xm, ym = xs if cd[xs[0]][2] else xs[::-1]; aX, a = cd[xm][0], cd[ym][0]; gx, gy = sg(aX), sg(a)
                cc = simp((aX*a+bbc(xm, ym, kin).scale(-1)).scale(gx*gy)); a = conv(a.scale(gy)); aX = conv(aX.scale(gx)); cc = conv(cc)
                lib = lib_words('box', 2); pre = cc.inv().scale(gx*gy); io = simp((aX+cc.scale(-1))*aX.inv()); L = {'o': io}
            L['p'] = simp(c(1)+a.scale(-1)+rx.scale(-1)); L['m'] = simp(c(1)+a.scale(-1)+rx)   # inverse letters 1/t
            dead = {q for q, r in L.items() if not r.n}; at0 = {q: r(mpf(0)) for q, r in L.items() if r.n}
            L = {q: r.inv() for q, r in L.items() if r.n}; L['1'] = c(1); L['0'] = Rat([])
            def lim(ws, at0=at0):
                if any(q != '1' and abs(at0[q]) < TOL for q in ws): return mpf(0)
                w = tuple(letter(1/at0[q]) if q != '1' else letter(mpf(1)) for q in ws); return evalw({w: mpf(1)}, mpf(1))
            memo = {}; pure = {}; con = {}
            for k, f in lib.items():
                pure[k] = {}; con[k] = {(): mpf(0)}
                for ws, cf in f.items():
                    if dead & set(ws): continue
                    if k < 2: pure[k] = wadd(pure[k], fibre(ws, L, memo, lim), num(cf))
                    else: con[k][()] += num(cf)*lim(ws)
            if DBG:
                aY = {q: r(X3) for q, r in L.items() if q in 'pmo'}
                for ws, f in memo.items():
                    dr = evalw({tuple(letter(aY[q]) if q != '1' else letter(mpf(1)) for q in ws): mpf(1)}, mpf(1)); fv = evalw(f, X3)
                    print(key, ws, mp.nstr(dr, 12), mp.nstr(dr-fv, 5), {q: mp.nstr(1/x if abs(x)>TOL else mp.inf, 8) for q, x in at0.items()}, {q: mp.nstr(x, 6) for q, x in aY.items()})
            pure[2] = con[2]                     # eps^2 enters only through its value at y = 0 (residue term)
            gl.append(('G3', 1, key, simp(pre), pure))
        fac0 = lambda x: conv(wr)(x)
        treat(gl, I3, simp(jac*conv(wr*ker)), None, EV3, X3)
        SX = parfrac(simp(jac*Rat.make([Q(1)], [Y, Q(-1)]).sub(P, S))) if A else None
    # words -> numbers, one evaluation per end point
    ends = {id(IY): YN}
    if g3: ends[id(I3)] = X3
    allw = {i: {w for mo in monos for (n, j), f in finite[mo].items() if j == i for w in f if w} | {w for L in TT.values() for _, f, I in L if id(I) == i for w in f if w} for i in ends}
    vals = {i: values(sorted(allw[i]), X) for i, X in ends.items()}
    ev = lambda f, i: sum(cf*(vals[i][w] if w else 1) for w, cf in f.items())
    for mo in monos:
        for (n, i), f in finite[mo].items(): total[mo][n] += ev(f, i)
    # plus prescription and delta(1 - v)
    ty3 = {}
    for (mo, n), L in TT.items():
        for RY, f, I in L:
            x = RY*ev(f, id(I)); TY[mo][n] += x
            if g3 and I is I3: ty3[(mo, n)] = ty3.get((mo, n), 0)+x
    if A and g3:
        sx = evalw(I3(SX, {(): mpf(1)}), X3)
        for (mo, n), x in ty3.items(): total[mo][n] -= num(A)*x*sx
    info = dict(words=sum(len(x) for x in allw.values()), letters=len(LET), maxw=max([len(w) for x in allw.values() for w in x]))
    A = num(A); lA = A*log(1-num(x0))
    for mo in monos:
        for n in range(-3, 2): total[mo][n] += lA*TY[mo][n]
    # colour of the g<-g kernel: everything above carries SUNN; B = b0 = 11/3 SUNN - 2/3 Nf
    res = {}
    def put(mo, n, x): res.setdefault(tuple(mo), {}); res[tuple(mo)][n] = res[tuple(mo)].get(n, 0)+x
    for mo in monos:
        for n in range(-3, 2):
            x, y = total[mo][n], TY[mo][n]
            if sun: put((mo[0]+1,)+mo[1:], n, x+mpf(11)/3*y); put((mo[0], mo[1]+1)+mo[2:], n, -mpf(2)/3*y)
            else: put(mo, n, x+(mpf(3)/2*y if kern == 'u<-u' else 0))
    for n, o in zip(range(-3, 2), d['delta']):
        for mo, x in o.items(): put(mo, n, mpf(x.strip()))
    if d.get('cf2', kern in ('u<-u', 'g<-u')):                 # overall 2 C_F = SUNN - 1/SUNN
        r2 = {}
        for mo, f in res.items():
            for n, x in f.items():
                for sh, g in ((1, 1), (-1, -1)): q = (mo[0]+sh,)+mo[1:]; r2.setdefault(q, {}); r2[q][n] = r2[q].get(n, 0)+g*x
        res = r2
    return res, TY, info

if __name__ == '__main__':
    import time; t0 = time.time(); res, TY, info = line(sys.argv[1])
    print(info, '%.0f s' % (time.time()-t0))
    for mo in sorted(res): print(mo, [mp.nstr(res[mo][n], 25) for n in range(-3, 2)])

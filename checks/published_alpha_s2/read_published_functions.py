# read_published_functions.py: evaluates the published FORM files at one point
# read_published_functions.py (2026-12-30): numerical value of the published SIDIS coefficient functions (FORM text of arXiv:2401.16281, 2510.00100) at one point x, z < 1, all scales = Q.
import re
from mpmath import mp, mpf, log, polylog, sqrt, pi, zeta, atan, quad, inf
mp.dps = 40
def split(e):                                   # top-level +/- terms: list of (sign, term); a sign after ^ belongs to an exponent
    out = []; d = 0; cur = ''; sg = 1
    for i, c in enumerate(e):
        if c in '([': d += 1
        elif c in ')]': d -= 1
        if d == 0 and c in '+-' and not (i and e[i-1] in '^*'):
            if cur: out.append((sg, cur))
            cur = ''; sg = 1 if c == '+' else -1
        else: cur += c
    if cur: out.append((sg, cur))
    return out
def factors(t):
    out = []; d = 0; cur = ''
    for c in t:
        if c in '([': d += 1
        elif c in ')]': d -= 1
        if d == 0 and c == '*': out.append(cur); cur = ''
        else: cur += c
    out.append(cur); return out
class Form:
    def __init__(s, fn, x, z, NF=5, NC=3):
        t = open(fn, errors='replace').read(); s.def_ = {}
        for m in re.finditer(r'^id\s+(\w+)\s*=(.*?);', t, re.M | re.S): s.def_[m.group(1)] = re.sub(r'\s+', '', m.group(2))
        x, z = mpf(x), mpf(z); p2 = 1+2*x+x*x-4*x*z
        s.v = {'x': x, 'z': z, 'NC': mpf(NC), 'NF': mpf(NF), 'pi': +pi, 'zeta3': zeta(3), 'zeta2': pi**2/6, 'LMUR': mpf(0), 'LMUF': mpf(0), 'LMUA': mpf(0), 'sqrtxz1': sqrt(1-2*z+z*z+4*x*z), 'poly2': p2, 'sqrtxz2': sqrt(p2), 'sqrtxz3': sqrt(x/z),
               'ln2': log(2), 'rln2': log(2)}
        s.m = {}; s.bad = False; s.reg = {}
    def fun(s, n, a):
        if n == 'ln':
            if a <= 0: s.bad = True; return log(abs(a)) if a else mpf(0)
            return log(a)
        if n in ('Li2', 'Li3'):
            if a > 1: s.bad = True
            r = polylog(int(n[2]), a); return r.real if hasattr(r, 'real') else r
        if n == 'ArcTan': return atan(a)
        if n == 'InvTanInt': return quad(lambda u: atan(u)/u if u else mpf(1), [0, a/2, a])
        raise KeyError(n)
    def factor(s, f):
        if f in s.m: return s.m[f]
        m = re.match(r'^(.*)\^(-?\d+)$', f)
        if m and s._closed(m.group(1)): r = s.factor(m.group(1))**int(m.group(2))
        elif f[0] in '([' and s._match(f, 0) == len(f)-1: r = s.ev(f[1:-1])
        elif re.match(r'^\d+(/\d+)?$', f): a = f.split('/'); r = mpf(a[0])/(mpf(a[1]) if len(a) > 1 else 1)
        elif f in s.v: r = s.v[f]
        elif re.match(r'^\d+/', f): a, b = f.split('/', 1); r = mpf(a)/s.factor(b)
        else:
            m = re.match(r'^(\w+)\((.*)\)$', f); n = m.group(1)
            if n in ('Dd', 'Dn'): r = mpf(0)     # x, z < 1: Dd = 0; Dn(a,[1-x]) handled below
            if n == 'Dn': a, b = m.group(2).split(',', 1); w = s.factor(b); r = log(w)**int(a)/w
            elif n == 'Dd': r = mpf(0)
            else: r = s.fun(n, s.ev(m.group(2)))
        s.m[f] = r; return r
    def _match(s, f, i):
        d = 0
        for j in range(i, len(f)):
            if f[j] in '([': d += 1
            elif f[j] in ')]':
                d -= 1
                if d == 0: return j
    def _closed(s, f):
        d = 0
        for c in f:
            d += (c in '([') - (c in ')]')
            if d < 0: return False
        return d == 0
    def ev(s, e):
        tot = mpf(0)
        for sg, t in split(e):
            fs = factors(t); th = [f for f in fs if f.startswith('T(')]
            if th:                               # region: valid where every logarithm and dilogarithm inside is real
                r = th[0][2:-1]; old = s.bad; s.bad = False; mm = s.m; s.m = dict(mm); v = mpf(1)
                for f in fs:
                    if f is not th[0]: v *= s.factor(f)
                ok = not s.bad; s.bad = old; s.m = mm; s.reg.setdefault(r, set()).add(ok)
                if ok: s.region_terms.append((r, sg*v))
                continue
            v = mpf(sg)
            for f in fs: v *= s.factor(f)
            tot += v
        return tot
    def get(s, n):
        s.region_terms = []; v = s.ev(s.def_[n]); R = {}
        for r, w in s.region_terms: R.setdefault(r, mpf(0)); R[r] += w
        return v, R

# polylogarithms.py: numerical values of Goncharov polylogarithms
# polylogarithms.py (2026-12-31): G(a1,...,an; y) by power series along a path (outermost kernel dt/(t-a1), G(0,...,0;y) = ln^n y/n!); own evaluator for the
# published formulas.  Letters are complex numbers; a real letter with a side (+1: a + i0, -1: a - i0, 0: rule 'argument above', path passes above) is
# given as (value, side).  First disk around 0 with powers of ln t, then Taylor disks; a letter on the path is passed on a half circle.
from mpmath import mp, mpf, mpc, log, pi
EPS = mpf(10)**-25
def ser_mul_inv(F, a, c, N):          # coefficients of F(c+u)/(c+u-a) for a != c: F * (-1/(a-c)) Sum (u/(a-c))^k ; recursion g_n = (g_(n-1) - f_n)/(a-c)
    d = a-c; g = []; p = mpf(0)
    for n in range(N): p = (p-F[n])/d; g.append(p)
    return g
def path(y, lets):                    # vertices from 0 to y; real letters strictly between 0 and y are passed on the side opposite to their i0
    y = mpc(y); vs = []; ay = abs(y); dirn = y/ay
    for a, s in lets:
        r = mpc(a)/dirn
        if abs(r.imag) < EPS*ay and EPS*ay < r.real < ay*(1-EPS): vs.append((r.real, s))
    pos = {}
    for r, s in vs:
        k = next((q for q in pos if abs(q-r) < EPS*ay), None)
        if k is None: pos[r] = s
        elif s and pos[k] and s != pos[k]: raise ValueError('pinch')
        elif s: pos[k] = s
    al = sorted([abs(mpc(a)) for a, s in lets if abs(mpc(a)) > EPS]); return dirn, ay, sorted(pos.items())
def G(word, y):
    word = [(mpc(a), s) for a, s in word]; y = mpc(y); n = len(word)
    if n == 0: return mpc(1)
    dirn, ay, pos = path(y, word); N = int(mp.prec*1.0)+8; nz = [a for a, s in word if abs(a) > EPS]
    # vertices
    V = []; ends = [mpc(0)]
    allr = [mpc(a)/dirn for a in nz]
    for r, s in pos:
        rho = min([r, ay-r]+[abs(q-r) for q in allr if abs(q-r) > EPS*ay])/2; sg = -1 if s > 0 else 1    # letter above the axis: path below
        ends += [mpc(r-rho), mpc(r, sg*rho), mpc(r+rho)]
    ends.append(mpc(ay)); ends = [e*dirn for e in ends]
    # refine so that every step is at most half the distance of its start to the nearest letter (0 counts as a letter after the first step)
    F0 = None; cur = mpc(0); vals = None; seq = ends[1:]
    R0 = min([abs(a) for a in nz], default=None)
    def first(t):                     # all suffix words at t inside the first disk
        L = log(t); S = {0: [mpf(1)]+[mpf(0)]*(N-1)}; out = [mpc(1)]
        for k in range(n-1, -1, -1):
            a = word[k][0]; T = {}
            if abs(a) <= EPS:
                for p in sorted(S, reverse=True):     # int t^(m-1) ln^p t: m > 0: Sum (-1)^i p!/(p-i)! t^m ln^(p-i)/m^(i+1); m = 0: ln^(p+1)/(p+1)
                    f = S[p]
                    if f[0] != 0: T.setdefault(p+1, [mpf(0)]*N); T[p+1][0] += f[0]/(p+1)
                    co = mpf(1)
                    for i in range(p+1):
                        T.setdefault(p-i, [mpf(0)]*N); tt = T[p-i]
                        for m in range(1, N): tt[m] += co*f[m]/mpf(m)**(i+1)
                        co *= -(p-i)
            else:
                for p in S:
                    g = ser_mul_inv(S[p], a, mpf(0), N); co = mpf(1)
                    for i in range(p+1):
                        T.setdefault(p-i, [mpf(0)]*N); tt = T[p-i]
                        for m in range(1, N): tt[m] += co*g[m-1]/mpf(m)**(i+1)
                        co *= -(p-i)
            S = T; v = mpc(0)
            for p, f in S.items():
                h = mpc(0)
                for c in reversed(f): h = h*t+c
                v += h*L**p
            out.append(v)
        return out                    # out[j] = G(last j letters; t)
    def step(c, t, vals):             # vals at c -> vals at t
        u = t-c; F = [mpf(1)]+[mpf(0)]*(N-1); out = [mpc(1)]
        for j in range(1, n+1):
            a = word[n-j][0]; g = ser_mul_inv(F, a, c, N); F = [vals[j]]+[g[m-1]/m for m in range(1, N)]; h = mpc(0)
            for q in reversed(F): h = h*u+q
            out.append(h)
        return out
    for tgt in seq:
        while abs(tgt-cur) > EPS*ay:
            if vals is None: R = R0 if R0 is not None else abs(tgt)*4
            else: R = min(abs(a-cur) for a, s in word) if word else abs(tgt)
            d = tgt-cur; l = abs(d); nxt = tgt if l <= R*mpf('0.5') else cur+d/l*R*mpf('0.5')
            vals = first(nxt) if vals is None else step(cur, nxt, vals); cur = nxt
    return vals[n]
if __name__ == '__main__':
    from mpmath import polylog, zeta, quad
    mp.dps = 30; z = mpf('0.37')
    print(mp.nstr(G([(0, 0), (0, 0), (1, 0)], z)+polylog(3, z), 5), mp.nstr(G([(0, 0), (0, 0), (0, 0), (1, 0)], mpf(1))+zeta(4), 5), mp.nstr(G([(0, 0)]*3, z)-log(z)**3/6, 5),
      mp.nstr(G([(1, 0), (0, 0)], z)-(log(z)*log(1-z)+polylog(2, z)), 5), mp.nstr(G([(mpf('.2'), 1)], z)-(log(abs(1-z/mpf('.2')))+1j*pi), 5), mp.nstr(G([(mpf('.2'), -1)], z)-(log(abs(1-z/mpf('.2')))-1j*pi), 5))
    f = lambda t: log(1-t/mpf('-.3'))*log(t)/(t-2); print(mp.nstr(G([(2, 0), (mpf('-.3'), 0), (0, 0)], z)+G([(2, 0), (0, 0), (mpf('-.3'), 0)], z)-quad(f, [0, z/9, z]), 5))

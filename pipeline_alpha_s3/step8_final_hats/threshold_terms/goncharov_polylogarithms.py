#!/usr/bin/env python3
# goncharov_polylogarithms.py: numerical values of Goncharov polylogarithms
# goncharov_polylogarithms.py (2026-12-23, notes 245(i)): Goncharov polylogarithms G(a1,...,an; x) as iterated integrals along a path from 0 to x,
#   G(a1..an; x) = Int_0^x dt/(t - a1) G(a2..an; t),  G(0,..,0; x) = ln^n(x)/n!,
# evaluated by Chebyshev collocation on the path t = x w(tau), w(tau) = tau + i h(tau), tau in [0,1].  A letter a with a/x real in (0,1)
# lies on the straight segment; "sides" gives for it the sign of Im(a/x) in the limit from which the point is reached (+1: the letter is
# above the path, so the path is bent below it; -1: the reverse).  Trailing zeros are removed by the shuffle product with G(0; x) = lnx
# (the branch of the logarithm is an argument).  Any precision: mp.dps and the number of nodes.
from mpmath import mp, mpf, mpc, cos, sin, pi, tanh, cosh, log, matrix, factorial

class Path:
    def __init__(self, n=160):
        self.n = n
        th = [pi * (mpf(k) + mpf(1) / 2) / n for k in range(n)]
        self.tau = [(1 + cos(t)) / 2 for t in th]
        # Chebyshev coefficients from values, integration in coefficient space, evaluation at the nodes and at tau = 1
        Tm = [[(2 - (1 if j == 0 else 0)) / mpf(n) * cos(j * th[k]) for k in range(n)] for j in range(n)]
        Mi = [[mpf(0)] * n for _ in range(n + 1)]
        Mi[1][0] = mpf(1); Mi[2][1] = mpf(1) / 4
        for j in range(2, n):
            Mi[j + 1][j] += mpf(1) / (2 * (j + 1)); Mi[j - 1][j] -= mpf(1) / (2 * (j - 1))
        for c in range(n):
            Mi[0][c] = -sum((-1) ** j * Mi[j][c] for j in range(1, n + 1))
        MT = matrix(Mi) * matrix(Tm)                                   # (n+1) x n
        Ev = matrix([[cos(j * th[k]) for j in range(n + 1)] for k in range(n)])
        self.Cum = (Ev * MT) / 2                                        # values of Int_0^tau at the nodes
        self.End = (matrix([[mpf(1)] * (n + 1)]) * MT) / 2              # Int_0^1
    def integ(self, vals):
        v = matrix(vals)
        return list(self.Cum * v), (self.End * v)[0]

_PATHS = {}
def path(n):
    if n not in _PATHS: _PATHS[n] = Path(n)
    return _PATHS[n]

def bend(onseg, A=mpf(1) / 4):
    """onseg: list of (b, side) with b = a/x in (0,1), side = sign of Im(a/x) in the limit.  Returns h(tau), h'(tau)."""
    if not onseg: return (lambda t: mpf(0)), (lambda t: mpf(0))
    pts = sorted(set((mpf(b), int(sd)) for b, sd in onseg))
    for i in range(len(pts) - 1):
        if pts[i][0] == pts[i + 1][0]: raise ValueError("one letter, two sides")
    sg0 = -pts[0][1]; flips = []
    for i in range(len(pts) - 1):
        if pts[i][1] != pts[i + 1][1]:
            m = (pts[i][0] + pts[i + 1][0]) / 2; flips.append((m, 6 / (pts[i + 1][0] - pts[i][0])))
    def h(t):
        v = A * sg0 * sin(pi * t)
        for m, k in flips: v *= tanh(k * (t - m))
        return v
    def dh(t):
        base = A * sg0
        fac = [tanh(k * (t - m)) for m, k in flips]
        tot = pi * cos(pi * t)
        for f in fac: tot *= f
        for i, (m, k) in enumerate(flips):
            term = sin(pi * t) * k / cosh(k * (t - m)) ** 2
            for j, f in enumerate(fac):
                if j != i: term *= f
            tot += term
        return base * tot
    return h, dh

class GPL:
    """all G(...; x) for one end point x; letters complex or real; sides: dict letter -> +-1 for letters on the segment."""
    def __init__(self, x, lnx, sides=None, n=160):
        self.x = mpc(x); self.lnx = lnx; self.P = path(n); self.sides = sides or {}
        self.cache = {}; self.cacheG = {}
        on = []
        for a, sd in self.sides.items():
            b = mpc(a) / self.x
            if abs(b.imag) > mpf(10) ** (-mp.dps + 8) or not (0 < b.real < 1): raise ValueError("side given for a letter off the segment: %s" % a)
            on.append((b.real, sd))
        h, dh = bend(on)
        self.w = [mpc(t, h(t)) for t in self.P.tau]; self.dw = [mpc(1, dh(t)) for t in self.P.tau]
    def _chain(self, word):
        """word without trailing zero -> (values of G(word; x w(tau)) at the nodes, value at tau = 1)."""
        if word in self.cache: return self.cache[word]
        a = mpc(word[0]) / self.x
        if len(word) == 1: inner = [mpc(1)] * self.P.n
        else: inner = self._chain(word[1:])[0]
        b = a
        if a.imag == 0 and 0 < a.real < 1 and word[0] not in self.sides and not any(mpc(k) == mpc(word[0]) for k in self.sides):
            raise ValueError("letter on the segment without a side: %s (x = %s)" % (word[0], self.x))
        ig = [self.dw[k] / (self.w[k] - b) * inner[k] for k in range(self.P.n)]
        res = self.P.integ(ig)
        self.cache[word] = res
        return res
    def G(self, word):
        word = tuple(word)
        if word in self.cacheG: return self.cacheG[word]
        n = len(word)
        if n == 0: v = mpc(1)
        elif all(a == 0 for a in word): v = self.lnx ** n / factorial(n)
        elif word[-1] != 0: v = self._chain(word)[1]
        else:
            k = 0
            while word[-1 - k] == 0: k += 1
            head = word[:n - k]                                          # ends with a non-zero letter
            # G(head, 0^k) = (1/k) [ lnx G(head, 0^(k-1)) - sum_j G(head with a 0 inserted before position j, 0^(k-1)) ]
            tot = self.lnx * self.G(head + (0,) * (k - 1))
            for j in range(len(head)):
                tot -= self.G(head[:j] + (0,) + head[j:] + (0,) * (k - 1))
            v = tot / k
        self.cacheG[word] = v
        return v

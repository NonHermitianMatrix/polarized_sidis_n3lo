# interference_polarized.py: the same for longitudinally polarized partons
# interference_polarized.py (2026-12-30): helicity version of interference_split_regions.py: p-slash -> p-slash g5, k1-slash -> k1-slash g5 (both partons longitudinally polarized), interference e_q e_q'.  Compared with pair {4,4}.
import io, contextlib, interference_from_diagrams
from interference_from_diagrams import *
g5 = 1j*G[0]@G[1]@G[2]@G[3]
def termsH(p, q, k1, k2, k3):
    P, K1, K2, K3 = map(sl, (p, k1, k2, k3)); Ph = P@g5; K1h = g5@K1*(-1)          # u ubar for helicity h: (1/2)(1 + h g5) p-slash = p-slash (1 - h g5)/2
    pq, k2q, k1q, qk3 = p+q, k2-q, k1-q, q-k3; r = np.zeros((2, 2, 2)); Ph = -Ph; K1h = -K1h
    SA = sl(pq)/dot(pq, pq); SB = sl(k2q)/dot(k2q, k2q); SC = sl(k1q)/dot(k1q, k1q); SD = sl(qk3)/dot(qk3, qk3); gA = 1/dot(k1+k3, k1+k3); gB = 1/dot(p-k2, p-k2)
    def tr(gm, gn, i, j):
        tot = 0
        for a in range(4):
            for b in range(4):
                X = GL[a]@SA@gm if i == 0 else gm@SB@GL[a]; Yb = GL[b]@SC@gn if j == 0 else gn@SD@GL[b]
                tot += np.trace(K2@X@Ph@G[b])*np.trace(K1h@G[a]@K3@Yb)
        return tot
    for i in range(2):
        for j in range(2): g = sum(tr(G[m], GL[m], i, j) for m in range(4)); pp = tr(P, P, i, j); r[0, i, j], r[1, i, j] = 2*g.real*gA*gB, 2*pp.real*gA*gB
    return r
if __name__ == '__main__':
    import sys
    src = open('interference_split_regions.py').read(); exec(src[src.index('def rot'):src.index('Hb, Hp =')])
    Hb, Hp = Hat('qqbar'), Hat('qqprime'); c0 = 1/(12*np.pi**3)
    for S, t, y in ((3., -.5, .33), (2.31, -1.07, .9)):
        terms = termsH; r = integ2(S, t, y, 32, 12); d = F(r.sum((1, 2)), S)
        for n, h in enumerate(('F1', 'F2')):
            g = lambda H, **k: float(H(S, t, y, pair=4, **k)[h]['Regular']); odd = (g(Hb)-g(Hb, N=-3))/2; a, b, c = g(Hp, eq=1, eqp=0), g(Hp, eq=0, eqp=1), g(Hp, eq=1, eqp=1)
            print(S, t, y, h, 'direct', d[n]*c0, '| file i', c-a-b, '| a+b-odd', a+b-odd, '| a+b+odd', a+b+odd, flush=True)

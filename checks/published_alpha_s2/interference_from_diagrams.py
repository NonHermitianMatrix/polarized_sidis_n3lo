# interference_from_diagrams.py: interference of two quark charges from the four tree diagrams, with explicit Dirac matrices
# interference_from_diagrams.py (2026-12-30): e_q e_q' interference of q(p) gamma*(q) -> q(k2) q'(k1) qbar'(k3) from the four tree diagrams in four dimensions (it is finite): traces with explicit matrices,
# integrated over the directions of (k2, k3) at fixed s, t, s23.  Compared with Hqqprime (reference and our closed form) and with a + b - (odd part in N of Hqqbar).
import numpy as np
from our_functions import *
mp.dps = 20
I2 = np.eye(2); sx = np.array([[0,1],[1,0]],complex); sy = np.array([[0,-1j],[1j,0]]); sz = np.diag([1,-1]).astype(complex)
G = [np.kron(sz, I2)]+[np.kron(1j*sy, a) for a in (sx, sy, sz)]; gd = np.diag([1.,-1,-1,-1]); GL = [gd[m,m]*G[m] for m in range(4)]
sl = lambda k: sum(k[m]*GL[m] for m in range(4)); dot = lambda a, b: a[0]*b[0]-a[1:]@b[1:]
def kin(s, t, y, c, ph):          # rest frame of k2 + k3 = K
    # p + q = k1 + K;  invariants: 2 p.q = s+1, t = (q-k1)^2 = -1 - 2 q.k1, u-type: (p-k1)^2 = -1+... from s + t + u = -1 + y
    M = np.sqrt(y); u = -1+y-s-t                    # u = (p - k1)^2 = -2 p.k1
    # energies in K frame: k1.K = (s - y)/2, p.K = p.(p+q-k1) = (s+1)/2 + u/2
    E1 = (s-y)/2/M; Ep = ((s+1)/2+u/2)/M; k1 = np.array([E1, 0, 0, E1]); pk = -u/2; ct = 1-pk/(E1*Ep)
    p = Ep*np.array([1, np.sqrt(max(0, 1-ct*ct)), 0, ct]); K = np.array([M, 0, 0, 0]); q = k1+K-p; sn = np.sqrt(1-c*c)
    n = np.array([sn*np.cos(ph), sn*np.sin(ph), c]); k2 = M/2*np.r_[1, n]; k3 = M/2*np.r_[1, -n]; return p, q, k1, k2, k3
def terms(p, q, k1, k2, k3):       # contractions g_{mu nu} and p_mu p_nu of A_i^mu (B_j^nu)^* + c.c., i, j = 1, 2
    P, K1, K2, K3 = map(sl, (p, k1, k2, k3)); pq, k2q, k1q, qk3 = p+q, k2-q, k1-q, q-k3; r = np.zeros((2, 2, 2))
    SA = sl(pq)/dot(pq, pq); SB = sl(k2q)/dot(k2q, k2q); SC = sl(k1q)/dot(k1q, k1q); SD = sl(qk3)/dot(qk3, qk3); gA = 1/dot(k1+k3, k1+k3); gB = 1/dot(p-k2, p-k2); Ps = P
    def tr(gm, gmL, gn, i, j):     # photon vertex gm in A, gn in the conjugate of B
        tot = 0
        for a in range(4):
            for b in range(4):
                X = GL[a]@SA@gm if i == 0 else gm@SB@GL[a]
                Yb = (G[b] if False else GL[b]@SC@gn) if j == 0 else gn@SD@GL[b]      # reversed order of B: [gn SC Gb]^bar = Gb SC gn ; [Gb SD gn]^bar = gn SD Gb
                tot += np.trace(K2@X@P@G[b])*np.trace(K1@G[a]@K3@Yb)
        return tot
    for i in range(2):
        for j in range(2):
            g = sum(tr(G[m], None, GL[m], i, j) for m in range(4)); pp = tr(Ps, None, Ps, i, j); r[0, i, j], r[1, i, j] = 2*g.real*gA*gB, 2*pp.real*gA*gB
    return r
def integ(s, t, y, nc=48, nf=24):
    # substitution c = sin(pi u / 2)-type nodes: Gauss-Legendre in angle theta, trapezoid in phi (half range by symmetry)
    x, w = np.polynomial.legendre.leggauss(nc); th = (x+1)*np.pi/2; w = w*np.pi/2*np.sin(th); xf, wf = np.polynomial.legendre.leggauss(nf); ph = (xf+1)*np.pi/2; wf = wf/2
    r = 0
    for a, wa in zip(th, w):
        for f, wb in zip(ph, wf): r = r+wa/2*wb*terms(*kin(s, t, y, np.cos(a), f))
    return r
def F(r, s): xh = 1/(1+s); return .5*(-.5*r[0]+2*xh**2*r[1]), .5*(12*xh**3*r[1]-xh*r[0])
if __name__ == '__main__':
    Hb, Hp = Hat('qqbar'), Hat('qqprime')
    for S, t, y in ((3., -.5, .33), (3., -.5, 1.2), (2.31, -1.07, .9)):
        r = integ(S, t, y); r2 = integ(S, t, y, 32, 16); tot = F(r.sum((1, 2)), S); parts = [[F(r[:, i, j], S) for j in range(2)] for i in range(2)]
        o = []
        for h in ('F1', 'F2'):
            g = lambda H, **k: H(S, t, y, **k)[h]['Regular']; odd = (g(Hb)-g(Hb, N=-3))/2; a, b, c = g(Hp, eq=1, eqp=0), g(Hp, eq=0, eqp=1), g(Hp, eq=1, eqp=1); o.append((float(c-a-b), float(a+b-odd)))
        print(S, t, y, 'direct', tot, 'grid change', F((r-r2).sum((1, 2)), S)); print('   file/direct', o[0][0]/tot[0], o[1][0]/tot[1], '  (from qqbar)/direct', o[0][1]/tot[0], o[1][1]/tot[1])
        k = o[0][1]/tot[0]; print('   parts ij (F1,F2) in units of the hat:', [[tuple(round(float(v*k), 8) for v in parts[i][j]) for j in range(2)] for i in range(2)], 'file', o[0][0], o[1][0], flush=True)

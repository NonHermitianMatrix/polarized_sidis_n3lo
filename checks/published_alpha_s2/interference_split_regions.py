# interference_split_regions.py: the same with the two collinear regions integrated separately
# interference_split_regions.py: interference_from_diagrams.py with partition of the two collinear peaks (k3 || k1 and k2 || p), each integrated in polar coordinates around its own direction; fit of the file's interference by the four diagram products
import sys
from interference_from_diagrams import *
def rot(k, ax):     # orthonormal frame with third axis ax (in the x-z plane)
    e3 = ax/np.linalg.norm(ax); e2 = np.array([0., 1, 0]); e1 = np.cross(e2, e3); return e1, e2, e3
def integ2(s, t, y, nc=40, nf=16):
    p, q, k1, _, _ = kin(s, t, y, .3, .2); M = np.sqrt(y); x, w = np.polynomial.legendre.leggauss(nc); xf, wf = np.polynomial.legendre.leggauss(nf); r = 0
    for which, ax in ((0, -k1[1:]), (1, p[1:])):       # n = direction of k2; k3 || k1 at n = -k1, k2 || p at n = p
        e1, e2, e3 = rot(None, ax); u = (x+1)/2; th = np.pi*u*u; wt = w/2*2*np.pi*u*np.sin(th)
        for a, wa in zip(th, wt):
            for f, wb in zip((xf+1)*np.pi/2, wf/2):
                n = np.sin(a)*(np.cos(f)*e1+np.sin(f)*e2)+np.cos(a)*e3; k2 = M/2*np.r_[1, n]; k3 = M/2*np.r_[1, -n]
                dA, dB = 1-n@(-k1[1:])/k1[0], 1-n@p[1:]/p[0]; wg = dB/(dA+dB) if which == 0 else dA/(dA+dB); r = r+wa/2*wb*wg*terms(p, q, k1, k2, k3)
    return r
Hb, Hp = Hat('qqbar'), Hat('qqprime'); A, B = [], []; c0 = 1/(12*np.pi**3)
for S, t, y in ((3., -.5, .33), (3., -.5, 1.2), (2.31, -1.07, .9)):
    r = integ2(S, t, y); xh = 1/(1+S); d = F(r.sum((1, 2)), S); fl = []; good = []
    for h in ('F1', 'F2'):
        g = lambda H, **k: H(S, t, y, **k)[h]['Regular']; odd = (g(Hb)-g(Hb, N=-3))/2; a, b, c = g(Hp, eq=1, eqp=0), g(Hp, eq=0, eqp=1), g(Hp, eq=1, eqp=1); fl.append(float(c-a-b)); good.append(float(a+b-odd))
    print(S, t, y, '(from qqbar)/(direct/(12 pi^3)) =', good[0]/d[0]/c0, good[1]/d[1]/c0, ' file:', fl[0]/d[0]/c0, fl[1]/d[1]/c0, flush=True)
    for h in (0, 1): A.append([F(r[:, i, j], S)[h]*c0 for i in range(2) for j in range(2)]); B.append(fl[h])
sol, res, rk, sv = np.linalg.lstsq(np.array(A), np.array(B), rcond=None); print('fit of file by diagram products (11,12,21,22):', sol, 'residual', res, 'max', max(abs(np.array(A)@sol-B)))

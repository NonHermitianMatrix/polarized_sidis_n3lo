# published_coupled_functions.py: the published functions given by the linear system
# published_coupled_functions.py (2026-12-31): functions SIDISFrobInt[9153+5(i-1)+r, x, z] of arXiv:2612.41861 at x = 20/81, z = 323/405 from the 1238-component system (Data block "Coupled", read as data).
# r = 0: projection R_i; r = 1, 2: integral in x from x0 to 1; r = 3, 4: integral in z from z0 to 1 (regularized values as described in Definitions.wl).
import sys, json, re, subprocess, time, pickle
from fractions import Fraction as Fr
import numpy as np, sympy as sp
from mpmath import mp, mpf, mpc, sqrt, pi, zeta, log, matrix, lu_solve, qr_solve
from multiprocessing import Pool
from read_wxf import block
from polylogarithms import G
mp.dps = 34; base = '/path/to/workdir/detector_test/nnlo/cl3/pub/'; t0 = time.time(); c = json.loads(block('Coupled')); NC = int(sys.argv[1])
P = (Fr(8, 13), Fr(2, 7)); T = (Fr(20, 81), Fr(323, 405)); f2 = lambda q: mpf(q.numerator)/q.denominator
u, v = f2(P[0]), f2(P[1]); g = {'x': u, 'z': v, 'sx': sqrt(u), 'sz': sqrt(v), 'sa': sqrt((1+u)**2-4*u*v), 'sb': sqrt((1-v)**2+4*u*v), 'I': mpc(0, 1), 'M': mpf}
def num(s):
    assert re.fullmatch(r'[-+*/^()0-9 xzsabI]+', s), s; return mpc(eval(re.sub(r'(\d+)', r'M(\1)', s.replace('^', '**')), {}, g))
def wd(w): a = [num(q) for q in w]; a = [q.real if abs(q.imag) < mpf(10)**-30 else q for q in a]; return G([(q, 0) for q in a[:-1]], a[-1])
polys = {}; plist = []
def pid(p):          # p: dict (a, b) -> Fraction
    k = tuple(sorted(p.items()))
    if k not in polys: polys[k] = len(plist); plist.append(p)
    return polys[k]
rd = lambda t: {(q[0], q[1]): Fr(int(q[2])) for q in t}
def mul(p, q):
    r = {}
    for (a, b), x in p.items():
        for (d, e), y in q.items(): r[a+d, b+e] = r.get((a+d, b+e), 0)+x*y
    return {k: x for k, x in r.items() if x}
kern = [(rd(a), rd(b)) for a, b in c['kernels']]
def roots(dens, A, B):       # zeros s of the denominators on (x, z) = A + s (B - A)
    s, X, Z = sp.symbols('s X Z'); R = set(); fs = set()
    for d in dens:
        e = sp.Add(*[sp.Rational(x.numerator, x.denominator)*X**a*Z**b for (a, b), x in d.items()]); fs |= {q for q, m in sp.factor_list(e)[1]}
    for q in fs:
        w = sp.Poly(sp.expand(q.subs({X: sp.Rational(*A[0].as_integer_ratio())+s*sp.Rational(*(B[0]-A[0]).as_integer_ratio()), Z: sp.Rational(*A[1].as_integer_ratio())+s*sp.Rational(*(B[1]-A[1]).as_integer_ratio())})), s)
        if w.degree() > 0: R |= {complex(r) for fa, m in sp.factor_list(w)[1] for r in sp.Poly(fa, s).nroots(n=20)}
    return sorted(R, key=lambda z: (z.real, z.imag)), len(fs)
def pieces(R, end, extra=()):            # path 0 -> end in s, real zeros passed above; pieces at most 0.8 of the distance to the nearest zero; extra stops
    real = sorted({round(z.real, 13) for z in R if abs(z.imag) < 1e-12 and 1e-9 < z.real < end-1e-9}); path = [0j]
    for z in real: d = min([z, end-z]+[abs(q-z) for q in R if abs(q-z) > 1e-9]+[abs(e-z) for e in extra]); path += [z-d/2, z+1j*d/2, z+d/2]
    path = sorted([q for q in path if q.imag == 0]+list(extra)+[end], key=lambda q: q.real) if not real else path+[end]
    if real: path = [q for q in path]+[]; path = sum([[a]+sorted([e for e in extra if a.real < e < b.real and a.imag == b.imag == 0]) for a, b in zip(map(complex, path), map(complex, path[1:]))], [])+[complex(end)]
    rat = lambda z: (Fr(z.real).limit_denominator(2**40), Fr(z.imag).limit_denominator(2**40)); path = [rat(complex(q)) for q in path]
    cx = lambda a: complex(float(a[0]), float(a[1]))
    def dist(q, a, b): w = ((q-a)*(b-a).conjugate()).real/abs(b-a)**2; w = min(1, max(0, w)); return abs(q-a-w*(b-a))
    def split(a, b):
        if min(dist(q, cx(a), cx(b)) for q in R) >= 0.8*abs(cx(b)-cx(a)): return [b]
        m = ((a[0]+b[0])/2, (a[1]+b[1])/2); return split(a, m)+split(m, b)
    full = [path[0]]
    for a, b in zip(path, path[1:]):
        if a != b: full += split(a, b)
    return real, full
def solve(name, A, B, Y, rows, ks, full):    # rows: per component list (axis, comp, kernel, weight); ks: kernel list (num, den)
    pn = [(pid(a), pid(b)) for a, b in ks]; S = lambda q: mp.nstr(f2(q) if isinstance(q, Fr) else q, 36, strip_zeros=False)
    with open(base+name+'.in', 'w') as f:
        w = lambda *a: f.write(' '.join(map(str, a))+'\n'); w(S(A[0]), S(B[0]-A[0]), S(A[1]), S(B[1]-A[1])); w(len(Y), len(ks), len(plist), sum(map(len, plist)), sum(map(len, rows)), len(full)-1, max(max(k) for p in plist for k in p))
        for q in Y: q = mpc(q); w(S(q.real), S(q.imag))
        for p in plist: w(len(p), *('%d %d %s' % (a, b, S(x)) for (a, b), x in p.items()))
        for a, b in pn: w(a, b)
        for r in rows: w(len(r), *('%d %d %d %s' % (d, i, k, S(q)) for d, i, k, q in r))
        for a in full: w(S(a[0]), S(a[1]))
    o = subprocess.run([base+'y208_solve', base+name+'.in', base+name+'.out', '32', base+name+'.ends'], capture_output=True, text=True, env={'OMP_NUM_THREADS': str(NC)}).stdout; print(name, o.strip().split('\n')[-2:], round(time.time()-t0), 's', flush=True); assert 'done' in o
    E = []
    for l in open(base+name+'.ends'): q = l.split()[1:]; E.append([mpc(q[2*i], q[2*i+1]) for i in range(len(Y))])
    return E
R0 = [[(d, i-1, k-1, 1) for d in (0, 1) for i, k in c['mats'][d][j]] for j in range(1238)]
val = lambda p, x, z: sum((f2(q)*x**a*z**b for (a, b), q in p.items()), mpf(0))
def proj(i, Y, x, z): return sum((val(kern[k-1][0], x, z)/val(kern[k-1][1], x, z)*Y[m-1] for m, k in c['coef'][i]), mpc(0))
if __name__ == '__main__':
    with Pool(NC) as p: W = p.map(wd, c['words'], chunksize=4)
    gg = [g['sa'], g['sb'], g['sx'], mpc(0, 1)*g['sz']]; Y0 = []
    for p_, q_, l, r in c['states']:
        y = mpc(0, 1)**(r//16)*pi**p_*zeta(3)**q_
        for i in l: y *= W[i-1]
        b = [(r % 16) >> k & 1 for k in range(4)]                                   # Reverse[IntegerDigits[r mod 16, 2, 4]]: least significant digit first
        for k in range(4): y *= gg[k]**b[k]
        Y0.append(y.real)
    print('start values', len(W), 'words', round(time.time()-t0), 's', flush=True)
    dk = {tuple(sorted(d.items())): d for n, d in kern}; R, nf = roots(dk.values(), P, T); real, full = pieces(R, 1.0); print('factors', nf, 'real zeros on the segment', real, 'pieces', len(full)-1, flush=True)
    YT = solve('cou0', P, T, Y0, R0, kern, full)[-1]; x0, z0 = f2(T[0]), f2(T[1]); RT = [proj(i, YT, x0, z0) for i in range(36)]; out = {9153+5*i: RT[i].real for i in range(36)}
    print('largest imaginary part of a component at the end', mp.nstr(max(abs(q.imag) for q in YT), 5))
    labs = [int(a) for a in open(base+'labels.txt').read().split()]
    for d in (0, 1):
        need = [((j-9153)//5, (j-9153) % 5) for j in labs if (j-9153) % 5 in ((1, 2) if d == 0 else (3, 4))]
        ks = list(kern); rows = [[t for t in r if t[0] == d] for r in R0]+[[]]; Y = list(YT)+[mpf(1)]; f0 = []; q0 = T[d]; one = {(0, 0): Fr(1)}; mono = lambda n, a=Fr(1): {((n, 0) if d == 0 else (0, n)): a}
        ks.append((one, {**mono(1), (0, 0): -q0})); k1 = len(ks)-1
        for i, r in need:
            h, b = c['last'][i][d][(r-1) % 2]; M = h+3; num_ = {}
            for j in range(5):
                e = h+j-1                                                          # y^h b_j y^(j-2), j = 1..5
                if b[j]: (n, _), = [((M-e), 0)]; num_[(n, 0) if d == 0 else (0, n)] = num_.get((n, 0) if d == 0 else (0, n), 0)+b[j]*q0**e
            den = mul(mono(M), {**mono(1), (0, 0): -q0}); row = []
            for m, k in c['coef'][i]: ks.append((mul(kern[k-1][0], num_), mul(kern[k-1][1], den))); row.append((d, m-1, len(ks)-1, 1))
            f0.append(sum(b)*RT[i]); row.append((d, 1238, k1, -f0[-1].real)); rows.append(row); Y.append(mpf(0))
        E = (Fr(1), T[1]) if d == 0 else (T[0], Fr(1)); R, nf = roots(dk.values(), T, E); dl = [Fr(1, 2**k) for k in range(5, 45)]; real, full = pieces([r for r in R if abs(r) > 1e-9], 1.0-2.0**-5); full = full+[(1-q, Fr(0)) for q in dl[1:]]     # last part: distances 2^-5, 2^-6, ..., 2^-44 to the end point
        print('direction', 'xz'[d], 'real zeros', real, 'pieces', len(full)-1, 'imaginary parts of the subtractions', mp.nstr(max(abs(q.imag) for q in f0), 3), flush=True)
        En = solve('cou%d' % (d+1), T, E, Y, rows, ks, full); L = f2(1-q0)
        pts = [(f2(1-full[k+1][0])*L, En[k]) for k in range(len(En)) if full[k+1][1] == 0 and full[k+1][0] > Fr(9, 10)]; print('points near the end', len(pts), mp.nstr(pts[0][0], 4), mp.nstr(pts[-1][0], 4))
        for a, (i, r) in enumerate(need):
            J = [y[1239+a]+f0[a]*log((1-de)/f2(q0)-1) for de, y in pts]; res = []
            for nmax, kmax, kk in ((1, 6, 16), (2, 6, 10), (1, 5, 20)):                                      # J = Sum delta^n ln^k(delta), n = 0..nmax, k = 0..kmax; least squares on the points nearest to the end
                cols = [(n, k) for n in range(nmax+1) for k in range(kmax+1)]; use = [w_ for w_ in range(len(pts)) if pts[w_][0] < f2(1-q0)*mpf(2)**-kk*mpf('1.01')]
                A = matrix(len(use), len(cols)); bb = matrix(len(use), 1)
                for q, w_ in enumerate(use):
                    de = pts[w_][0]; bb[q] = J[w_].real
                    for n_, (n, k) in enumerate(cols): A[q, n_] = de**n*log(de)**k
                res.append((qr_solve(A, bb)[0] if len(use) > len(cols) else lu_solve(A, bb))[0])
            out[9153+5*i+r] = res[0]; print('label', 9153+5*i+r, mp.nstr(res[0], 14), 'differences to two other fits', mp.nstr(res[1]-res[0], 3), mp.nstr(res[2]-res[0], 3), flush=True)
    pickle.dump({k: mp.nstr(q, 25) for k, q in out.items()}, open(base+'coupled.pkl', 'wb')); print('done', round(time.time()-t0), 's')

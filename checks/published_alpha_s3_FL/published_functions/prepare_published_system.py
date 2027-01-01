# prepare_published_system.py: input files for the solution of the published system
# prepare_published_system.py (2026-12-31) dens | input: text inputs for y204_dens.wls and y204_solve from sys.pkl (read_published_system.py).
import sys, pickle, time
from fractions import Fraction as Fr
out = '/path/to/workdir/detector_test/nnlo/cl3/pub/'; t = time.time(); DE, ST, PA, PO, clo = pickle.load(open(out+'sys.pkl', 'rb')); print('loaded', round(time.time()-t), 's', flush=True)
P = (Fr(8, 13), Fr(2, 7)); T = (Fr(20, 81), Fr(323, 405))
if sys.argv[1] == 'dens':
    ds = sorted({PA[k][1] for r in DE for d, i, k, w in r}); L = {'+'.join('(%s)*a^%d*w^%d' % (c, p, q) for p, q, c in PO[d]).replace('+(-', '-(') for d in ds}
    open(out+'dens.txt', 'w').write('\n'.join(sorted(L))+'\n'); print('denominators', len(L)); sys.exit()
import gmpy2; from gmpy2 import mpq, mpfr; gmpy2.get_context().precision = 130
S = lambda q: '{0:.36e}'.format(mpfr(mpq(str(q))))
# path: real zeros passed on the lower side of s (sign of x - 8/13 is -1); pieces no longer than the distance to the nearest zero
R = [complex(*map(float, l.split())) for l in open(out+'roots.txt')]; RF = [l.split() for l in open(out+'roots.txt')]
real = sorted({round(z.real, 14) for z in R if abs(z.imag) < 1e-20 and 0 < z.real < 1}); print('real zeros on the segment', real)
nodes = [Fr(0)]
def pt(z): return (Fr(z.real).limit_denominator(2**30), Fr(z.imag).limit_denominator(2**30))
path = [(Fr(0), Fr(0))]
for z in real:
    d = min([z, 1-z]+[abs(q-z) for q in R if abs(q-z) > 1e-12]); rho = d/2; path += [pt(complex(z-rho, 0)), pt(complex(z, -rho)), pt(complex(z+rho, 0))]
path.append((Fr(1), Fr(0)))
def dist(q, a, b): u = ((q-a)*(b-a).conjugate()).real/abs(b-a)**2; u = min(1, max(0, u)); return abs(q-(a+u*(b-a)))
def split(a, b):
    ca, cb = complex(*map(float, a)), complex(*map(float, b))
    if min(dist(q, ca, cb) for q in R) >= abs(cb-ca)*0.8: return [b]
    m = ((a[0]+b[0])/2, (a[1]+b[1])/2); return split(a, m)+split(m, b)
full = [path[0]]
for a, b in zip(path, path[1:]):
    if a != b: full += split(a, b)
print('pieces', len(full)-1)
ps = sorted(PO); num = {p: i for i, p in enumerate(ps)}; nt = sum(len(PO[p]) for p in ps); dm = max(max(a, b) for v in PO.values() for a, b, c in v)
with open(out+'sys.in', 'w') as f:
    w = lambda *a: f.write(' '.join(map(str, a))+'\n')
    w(S(P[0]), S(T[0]-P[0]), S(P[1]), S(T[1]-P[1])); w(len(DE), len(PA), len(ps), nt, sum(map(len, DE)), len(full)-1, dm)
    for s in ST: w(S(s[0]), S(s[1]))
    for p in ps: w(len(PO[p]), *(('%d %d %s' % (a, b, S(c))) for a, b, c in PO[p]))
    for n, d in PA: w(num[n], num[d])
    for r in DE: w(len(r), *(('%d %d %d %s' % (d, i, k, S(c if not isinstance(c, tuple) else '%s/%s' % c[1:]))) for d, i, k, c in r))
    for a in full: w(S(a[0]), S(a[1]))
print('written', round(time.time()-t), 's; polynomial terms', nt, 'max power', dm)

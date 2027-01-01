# prepare_kernels.py: input of published_system_kernels.c
# prepare_kernels.py (2026-12-31): kern.in for published_system_kernels.c: the polynomials of the published system with exact integer coefficients (terms ordered by the first power; common denominator in front),
# numerator / denominator numbers of the kernels, points of the path (same as sys.in).
import sys, pickle, time
from fractions import Fraction as Fr
from math import lcm
out = '/path/to/workdir/detector_test/nnlo/cl3/pub/'; t = time.time(); DE, ST, PA, PO, clo = pickle.load(open(out+'sys.pkl', 'rb')); print('loaded', round(time.time()-t), 's', flush=True)
f0 = open(out+'sys.in'); head = f0.readline().split(); N, nk, np, nt, nd, npc, dm = map(int, f0.readline().split()); f0.close()
import subprocess; pc = subprocess.run(['tail', '-n', str(npc+1), out+'sys.in'], capture_output=True, text=True).stdout.split('\n')[:npc+1]
ps = sorted(PO); num = {p: i for i, p in enumerate(ps)}; assert len(ps) == np and len(PA) == nk; nrat = 0; big = 0
with open(out+'kern.in', 'w') as f:
    f.write(' '.join(head)+'\n%d %d %d %d %d\n' % (np, nt, nk, npc, dm))
    for p in ps:
        T = sorted((a, b, c) for a, b, c in PO[p]) if not any(isinstance(c, str) and '/' in c for a, b, c in PO[p]) else None; D = 1
        if T is None: nrat += 1; q = [(a, b, Fr(str(c))) for a, b, c in PO[p]]; D = lcm(*[c.denominator for a, b, c in q]); T = sorted((a, b, int(c*D)) for a, b, c in q)
        big = max(big, max(len(str(c)) for a, b, c in T)); f.write('%d %d ' % (len(T), D)+' '.join('%d %d %s' % q for q in T)+'\n')
    for n, d in PA: f.write('%d %d\n' % (num[n], num[d]))
    f.write('\n'.join(pc)+'\n')
print('written', round(time.time()-t), 's; polynomials with rational coefficients', nrat, 'longest coefficient', big, 'digits')

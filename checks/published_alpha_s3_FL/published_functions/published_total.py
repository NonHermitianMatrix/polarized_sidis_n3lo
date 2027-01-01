# published_total.py: sum of the published terms
# published_total.py (2026-12-31): published third-order F_L components at x = 20/81, z = 323/405: Sum c_j F_j + V - A, SU(3), as polynomial values at nf = 0, 1, 2 -> coefficients of nf^0,1,2.
import re, glob, pickle, os
from mpmath import mp, mpf, mpc, nstr, mpmathify
mp.dps = 30; b = '/path/to/workdir/detector_test/nnlo/cl3/pub/'
Y = [mpf(l.split()[0]) for l in open(b+'Y.txt')]; C = {int(k): mpmathify(v) for k, v in pickle.load(open(b+'coupled.pkl', 'rb')).items()}
for l in open(b+'coupled2.log'):                                         # the two fits with fewer correlated terms agree with each other: use the first of them
    if l.startswith('label'): q = l.split(); C[int(q[1])] = mpmathify(q[2])+mpmathify(q[-2])
col = lambda c, nf: (mpf(4)/3)**c[0]*mpf(3)**c[1]*(mpf(1)/2)**c[2]*(mpf(nf)**c[3] if c[3] else 1)*mpf(3)**c[4]*(mpf(40)/9)**c[5]
rat = lambda q: (lambda a: mpf(a[0])/mpf(a[1] if len(a) > 1 else 1))(q.split('/'))
for f in sorted(glob.glob(b+'rows_*.m')):
    c = f.split('rows_')[1][:-2]; t = re.sub(r'\\\n|\s+', '', open(f).read()); t = t[t.index('"rows"->'):]; S = {}; A = mpf(0)
    for j, m, v in re.findall(r'\{(\d+),\{([-\d,]+)\},(-?\d+(?:/\d+)?)\}', t):
        k = tuple(map(int, m.split(','))); p = rat(v)*Y[int(j)]; S[k] = S.get(k, mpf(0))+p; A = max(A, abs(p))
    if not os.path.exists(b+'VAnum_%s.pkl' % c): print(c, 'V, A missing'); continue
    r = pickle.load(open(b+'VAnum_%s.pkl' % c, 'rb')); P = []
    for nf in (0, 1, 2): P.append(sum(col(k, nf)*v for k, v in S.items())+mpc(r['V'][nf]).real-mpc(r['A'][nf]).real-sum(mpc(w[nf]).real*C[j] for j, w in r['Aj'].items()))
    c2 = (P[2]-2*P[1]+P[0])/2; c1 = P[1]-P[0]-c2; q = [P[0], c1, c2]; pickle.dump([nstr(a, 20) for a in q], open(b+'pub_%s.pkl' % c, 'wb'))
    print('%-10s' % c, 'nf^0 %-20s nf^1 %-20s nf^2 %-18s' % tuple(nstr(a, 12) for a in q), 'largest term', nstr(A, 3), 'V', nstr(mpc(r['V'][0]).real, 6), 'A', nstr(mpc(r['A'][0]).real, 6))

# x149_kitetrees (notes item 193): kite masters (allch_e_local/kites_g.txt, |Z| = 5): orientation a, b with a, a - X | b, b - X | a - b the five
# kite lines (incl. constants), trees E = E0 + E1 (mu_a z_a + mu_b z_b) (E = -P^2 on the slice at y = 0, a -> z_a X, b -> z_b X).
# Output allch_e_local/kitetrees_g.txt: "KTREE fam ix {line,index,E0,Ea,Eb} ..." and the class up to (a<->b, z -> 1-z).
import re, ast, collections, itertools
from fractions import Fraction as Fr
d = open('allch_e_local/families.m').read()
def fam(f):
    i = d.index('"%s" ->' % f); j = d.find('"F', i + 5); j = len(d) if j < 0 else j
    s = re.sub(r'\s+', '', d[i:j]); nums = list(map(int, re.findall(r'-?\d+', s.split('->',1)[1])))
    return [((nums[5*k], nums[5*k+1]), tuple(nums[5*k+2:5*k+5])) for k in range(len(nums)//5)]
G = [[Fr(0), Fr(2), Fr(7,4)], [Fr(2), Fr(-1), Fr(-1,4)], [Fr(7,4), Fr(-1,4), Fr(0)]]
dot = lambda u, v: sum(u[i]*G[i][j]*v[j] for i in range(3) for j in range(3))
X = (1, 1, -1)
add = lambda p, q, s=1: (tuple(p[0][j] + s*q[0][j] for j in range(2)), tuple(p[1][j] + s*q[1][j] for j in range(3)))
neg = lambda p: (tuple(-v for v in p[0]), tuple(-v for v in p[1]))
Xm = ((0, 0), X)
def tclass(trees):
    def lab(t):
        E0, Ea, Eb = t[2], t[3], t[4]; v, c = ('a', Ea) if Ea != 0 else (('b', Eb) if Eb != 0 else ('-', 0))
        ty = 'const' if v == '-' else ('z' if E0 == 0 else ('1-z' if E0 + c == 0 else 'lin'))
        return (v, ty, -t[1])
    base = [lab(t) for t in trees]
    def sym(ls, sw, rf):
        out = []
        for v, ty, p in ls:
            if sw and v in 'ab': v = 'b' if v == 'a' else 'a'
            if rf: ty = {'z': '1-z', '1-z': 'z'}.get(ty, ty)
            out.append('%s:%s^%d' % (v, ty, p))
        return ' '.join(sorted(out))
    return min(sym(base, sw, rf) for sw in (0, 1) for rf in (0, 1))
out = []; cls = collections.Counter()
for l in open('allch_e_local/kites_g.txt'):
    if not l.startswith('FACET'): continue
    m = re.match(r'FACET (\S+) (\d+) (\S+) ip (\S+) zero (\[.*?\]) pairs (\[.*?\]) trips', l.strip())
    f, i, ix = m.group(1), int(m.group(2)), m.group(3); Z = ast.literal_eval(m.group(5)); P = ast.literal_eval(m.group(6))
    if len(Z) != 5: continue
    L = fam(f); a = list(map(int, ix.split(',')))
    Pz = sorted({tuple(p) for p in P if p[0] in Z and p[1] in Z and list(L[p[1]-1][1][j] - L[p[0]-1][1][j] for j in range(3)) == list(X)})
    (p1, q1), (p2, q2) = Pz; dl = [k for k in Z if k not in (p1, q1, p2, q2)][0]
    sol = None
    for ra, rb in itertools.product((0, 1), repeat=2):
        A = L[q1-1] if not ra else add(Xm, L[q1-1], -1); B = L[q2-1] if not rb else add(Xm, L[q2-1], -1)
        if add(A, B, -1) in (L[dl-1], neg(L[dl-1])): sol = (A, B); break
    if sol is None: print('no kite orientation', f, i, ix); continue
    A, B = sol; det = A[0][0]*B[0][1] - A[0][1]*B[0][0]; trees = []
    for k in range(1, len(a)+1):
        if a[k-1] == 0 or k in Z: continue
        lp, cp = L[k-1]
        mu_a = Fr(lp[0]*B[0][1] - lp[1]*B[0][0], det); mu_b = Fr(A[0][0]*lp[1] - A[0][1]*lp[0], det)
        C = tuple(cp[j] - mu_a*A[1][j] - mu_b*B[1][j] for j in range(3))
        E0 = -dot(C, C); E1 = -2*dot(X, C)
        trees.append((k, a[k-1], E0, E1*mu_a, E1*mu_b))
    c = tclass(trees); cls[c] += 1
    out.append('KTREE %s %s %s %s' % (f, ix, ' '.join('{%d,%d,%s,%s,%s}' % (t[0], t[1], t[2], t[3], t[4]) for t in trees), '| ' + c))
open('allch_e_local/kitetrees_g.txt', 'w').write('\n'.join(out) + '\n')
for k, v in cls.most_common(): print(v, k)

# x149_kitecensus (2026-12-08, notes item 193): masters of the census (masters_g.txt) with >= 2 three-particle X-cuts; their lambda = -2
# facets at the census minimum; zero set of the facet; kite test (two X-pairs (a, a-X), (b, b-X) + the line a-b, all in the zero set);
# for each other line with index != 0: loop part and constant (tree data) -> allch_e_local/kites_g.txt
import sys, itertools
sys.argv = ['x', '8', 'allch_e_local/masters_g.txt', '/dev/null']
src = open('x107b_regions.py').read().split("if __name__ == '__main__':")[0]
src = src.replace("    nu = np.array(nu, dtype=float); nut = nu.sum(); out = {}", "    nu = np.array(nu, dtype=float); nut = nu.sum(); out = {}; allf = []")
src = src.replace("        out[ep] = min(ip, out.get(ep, 1e9))", "        out[ep] = min(ip, out.get(ep, 1e9)); allf.append((ep, ip, tuple(round(v, 4) for v in r)))")
src = src.replace("    return sorted(out.items())", "    return sorted(out.items()), allf")
ns = {'__name__': 'x149'}; exec(compile(src, 'x107b_regions.py', 'exec'), ns)
from multiprocessing import Pool
cX = [1, 1, -1]
def trips(L, pos):
    out = set()
    for t in itertools.combinations(pos, 3):
        for sg in itertools.product([1, -1], repeat=3):
            if all(sum(sg[m] * L[t[m]][0][j] for m in range(3)) == 0 for j in range(2)) and [sum(sg[m] * L[t[m]][1][j] for m in range(3)) for j in range(3)] == cX and L[t[0]][0] != (0, 0):
                out.add(t)
    return out
def job(fi):
    f, i, ix = fi; a = list(map(int, ix.split(','))); L = ns['fams'][f]; pos = [k for k, v in enumerate(a) if v > 0]
    T = trips(L, pos)
    if len(T) < 2: return None
    try: mins, allf = ns['regions']([L[k] for k in pos], [a[k] for k in pos])
    except Exception as ex: return 'ERR %s %s %s' % (f, i, str(ex)[:50])
    mn = {round(e): k for e, k in mins}
    if -2 not in mn: return 'NOLAM2 %s %s %s' % (f, i, ix)
    res = []
    for e, k, r in sorted(set(allf)):
        if round(e) != -2 or abs(k - mn[-2]) > 1e-6: continue
        Z = sorted(pos[j] + 1 for j in range(len(pos)) if abs(r[j]) < 1e-9)
        pairs = [(p + 1, q + 1) for p in pos for q in pos if p != q and L[p][0] == L[q][0] and [L[q][1][m] - L[p][1][m] for m in range(3)] == cX]
        res.append('FACET %s %s %s ip %g zero %s pairs %s trips %s' % (f, i, ix, k, Z, pairs, sorted(tuple(x + 1 for x in t) for t in T)))
    return '\n'.join(res) if res else 'NOFACET %s %s %s' % (f, i, ix)
if __name__ == '__main__':
    with Pool(8) as p: out = [o for o in p.map(job, ns['rows']) if o]
    open('allch_e_local/kites_g.txt', 'w').write('\n'.join(out) + '\n')
    print(len(out), 'masters with >= 2 X-triples')

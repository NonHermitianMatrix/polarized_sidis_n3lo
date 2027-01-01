# x111g_pairs (2026-12-08, notes item 192) = x111_pairs on the gen-frame census allch_e_local/masters_g.txt (x107b_regions).
# x111_pairs (2026-12-07, notes item 174): masters with several X-bubble pairs -> the pairs that are lambda=-1 facets at the census minimum
# (x107 LP polytope).  Output allch_e_local/pairs_S.txt: "XPAIR fam ix {{iA,iB},...}" (1-based lines, lines[iB]-lines[iA] = X).
import sys
fams_want = sys.argv[1:]; sys.argv = ['x', '8', 'allch_e_local/masters_g.txt', '/dev/null']
src = open('x107b_regions.py').read().split("if __name__ == '__main__':")[0]
src = src.replace("    nu = np.array(nu, dtype=float); nut = nu.sum(); out = {}", "    nu = np.array(nu, dtype=float); nut = nu.sum(); out = {}; allf = []")
src = src.replace("        out[ep] = min(ip, out.get(ep, 1e9))", "        out[ep] = min(ip, out.get(ep, 1e9)); allf.append((ep, ip, tuple(round(v, 4) for v in r)))")
src = src.replace("    return sorted(out.items())", "    return sorted(out.items()), allf")
ns = {'__name__': 'x111p'}; exec(compile(src, 'x107b_regions.py', 'exec'), ns)
cX = [1, 1, -1]; out = []
for f, i, ix in ns['rows']:
    if fams_want and f not in fams_want: continue
    a = list(map(int, ix.split(','))); L = ns['fams'][f]; pos = [k for k, v in enumerate(a) if v > 0]
    prs = [(p, q) for p in pos for q in pos if p != q and L[p][0] == L[q][0] and [L[q][1][m] - L[p][1][m] for m in range(3)] == cX]
    if len(prs) < 2: continue
    mins, allf = ns['regions']([L[k] for k in pos], [a[k] for k in pos])
    mn = {round(e): round(k) for e, k in mins}
    f1 = {r for e, k, r in {(round(e), round(k), r) for e, k, r in allf} if e == -1 and k == mn.get(-1)}
    ok = [(p + 1, q + 1) for p, q in prs if tuple(float(max(w) - x) for w in [[1 if k in (p, q) else 0 for k in pos]] for x in w) in f1]
    out.append('XPAIR %s %s {%s}' % (f, ix, ','.join('{%d,%d}' % t for t in ok)))
open('allch_e_local/pairs_g_new.txt', 'w').write('\n'.join(out) + '\n')
print('\n'.join(out))

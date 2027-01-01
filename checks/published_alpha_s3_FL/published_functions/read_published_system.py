# read_published_system.py: reads the published linear system
# read_published_system.py (2026-12-31): the linear system of arXiv:2612.41861 as read from the data: sizes, closure, denominators; saved as pickle for y204.
import sys, json, re, pickle, time, collections
sys.path.insert(0, '/path/to/workdir/detector_test/nnlo'); from read_wxf import block, IDX
t = time.time(); out = '/path/to/workdir/detector_test/nnlo/cl3/pub/'
cat = lambda pre: [e for i in range(sum(1 for k in IDX if re.fullmatch(pre+r'\d+', k))) for e in block(pre+str(i))]
DE = cat('DE'); ST = cat('Start'); PA = cat('Pair'); print('rows', len(DE), 'starts', len(ST), 'kernels', len(PA), round(time.time()-t), 's', flush=True)
nn = [len(r) for r in DE]; print('terms', sum(nn), 'max per row', max(nn)); print('start example', [str(q)[:60] for q in ST[0]], 'digits min', min((float(s[3]) for s in ST if str(s[3]).strip()), default=None) if len(ST[0]) > 3 else '')
need = set()
import glob
for f in glob.glob(out+'rows_*.m'): need |= {int(m) for m in re.findall(r'\{(\d+), \{-?\d', open(f).read())}
print('needed directly', len(need), max(need)); st = list(need); clo = set(need)
while st:
    j = st.pop()
    for d, i, k, w in DE[j]:
        if i not in clo: clo.add(i); st.append(i)
print('closure', len(clo)); ks = sorted({int(k) for j in clo for d, i, k, w in DE[j]}); ps = sorted({int(q) for k in ks for q in PA[k]}); dens = sorted({int(PA[k][1]) for k in ks})
print('kernels used', len(ks), 'polynomials used', len(ps), 'denominators', len(dens), round(time.time()-t), 's', flush=True)
PO = {}
for b in sorted({p//512 for p in ps}):
    B = block('Poly%d' % b)
    for q in range(len(B)): PO[b*512+q] = B[q]
PO = {p: json.loads(PO[p]) for p in ps}; print('polynomial terms', sum(map(len, PO.values())), 'max degree', max(max(a+b for a, b, c in v) for v in PO.values()), round(time.time()-t), 's', flush=True)
pickle.dump((DE, ST, [tuple(map(int, q)) for q in PA], PO, sorted(clo)), open(out+'sys.pkl', 'wb'), protocol=4)
sz = collections.Counter(max(a+b for a, b, c in PO[d]) for d in dens); print('denominator degrees', sorted(sz.items())); print('examples', [PO[d] for d in dens[:12]])

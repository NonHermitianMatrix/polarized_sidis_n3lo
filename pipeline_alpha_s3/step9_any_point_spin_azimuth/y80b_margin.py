# y80b_margin.py <tag> (= y80_margin.py with the cut criterion of the guard in the clean test)
# y80_margin.py <tag> (2026-12-24, batch job, read-only): is the margin in the coverage rule of y68_pre/y69_pre needed?
# For every family with rows of the UNION run (all old exports, no supplement) the block integrals are put in three classes:
#   A  inside an old seed line with the margin (lines + dots + 1, power + 1, dots + 1): "covered" in y69_pre
#   B  inside an old seed line as it stands (lines + dots, power, dots) but not with the margin: "not covered" in y69_pre
#   C  outside every old seed line
# and the union run is clean when its integral list before the restriction (masters_amp.txt) has only integrals of the keep list.
# If the old exports reduce their whole seed ranges, clean <=> C empty, whatever B is.
import sys, re, os, glob
D = '/path/to/workdir/detector_test/nnlo/'; tag = sys.argv[1]
fams = [l.strip() for l in open(D + 'fams_all.txt') if l.strip()]
tot = {}
cuts = {}
for l in open(D + 'logs_x01/x269b_tmp/gcuts.txt'):
    p = l.split()
    if len(p) >= 3: cuts[p[0]] = [set(int(c) for c in x) for x in p[3:]]
for F in fams:
    d = D + 'kf/%s_%s/' % (F, tag)
    if not os.path.exists(d + 'extra.eqns'):
        continue
    # rows of the union run: in union/ if the family was redone, else in the directory itself when its sources are old exports
    u = None
    if os.path.exists(d + 'union/masters_amp.txt'):
        u = d + 'union/'
    elif os.path.exists(d + 'sources.txt') and os.path.exists(d + 'masters_amp.txt'):
        src = open(d + 'sources.txt').read().split('|')[-1].split()
        if src and not any(x.startswith('%s_%s' % (F, tag)) for x in src):
            u = d
    if u is None:
        continue
    jobs = []
    seen = set()
    for e in (F, F + '_g1', F + '_g2', F + '_g1s3', F + '_g2s3', F + '_g2q'):
        if glob.glob(D + 'kf/%s/input_kira/%s/*.kira.gz' % (e, F)) and os.path.exists(D + 'kf/%s/job.yaml' % e):
            rp = os.path.realpath(D + 'kf/%s/input_kira' % e)
            if rp not in seen:
                seen.add(rp); jobs.append(D + 'kf/%s/job.yaml' % e)
    lines = sorted(set(tuple(int(x) for x in m.groups()) for j in jobs for m in re.finditer(r'sectors: \[(\d+)\], r: (\d+), s: (\d+), d: (\d+)', open(j).read())))
    def cov(sec, r, s, dd):
        return any((sec & S) == sec and r <= R and s <= Sm and dd <= Dm for (S, R, Sm, Dm) in lines)
    pat = re.compile(re.escape(F) + r'\[([-0-9,]*)\]')
    ints = set()
    with open(d + 'extra.eqns') as fh:
        for line in fh:
            ints.update(pat.findall(line))
    keep = set(pat.findall(open(d + 'keep_E.txt').read()))
    nA = nB = nC = 0; exC = []; exB = []
    for t in ints:
        a = [int(x) for x in t.split(',')]
        sec = sum(1 << i for i, x in enumerate(a) if x > 0); n = sum(1 for x in a if x > 0)
        dd = sum(x - 1 for x in a if x > 0); s = -sum(x for x in a if x < 0)
        if cov(sec, n + dd + 1, s + 1, dd + 1):
            nA += 1
        elif cov(sec, n + dd, s, dd):
            nB += 1; exB.append(t)
        else:
            nC += 1; exC.append(t)
    # y80b: as in y16b_guard.py, only integrals with a cut count (positive lines contain a cut set of gcuts.txt)
    left = set(t for t in set(pat.findall(open(u + 'masters_amp.txt').read())) - keep
               if any(c <= set(i + 1 for i, x in enumerate(t.split(',')) if int(x) > 0) for c in cuts.get(F, [])))
    key = ('C=0' if nC == 0 else 'C>0', 'B=0' if nB == 0 else 'B>0', 'clean' if not left else 'NOT clean')
    tot[key] = tot.get(key, 0) + 1
    print('%s: A %d B %d C %d | union: %d cut integrals outside the keep list %s%s' % (F, nA, nB, nC, len(left), sorted(left)[:2],
          ('; C e.g. ' + exC[0]) if exC else ''))
print()
for k in sorted(tot):
    print(k, tot[k])

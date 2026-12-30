# y68_pre.py <F> <kira dir> <file with integrals> [..] --specs <job.yaml> [..]   (2026-12-24)
# The part of a block that the existing exports of the family do not cover.  An old export reduces every integral of its seed ranges
# (its target line was not applied), and its seed lines were built from its own integrals with a margin of one dot and one numerator
# power.  A block integral (sector, dots, power) is taken as covered when the seed line it would need, (sector, lines + dots + 1,
# power + 1, dots + 1), lies inside an old seed line of the same or a larger sector.  The others are written as targets of a Kira job
# whose seeds are their Pareto points per sector with the same margin: the supplement of the old exports for this block.
# Exit code 3: nothing uncovered (no supplement needed).
import sys, re
F, kdir = sys.argv[1], sys.argv[2]
rest = sys.argv[3:]
k = rest.index('--specs')
eqf, jobs = rest[:k], rest[k + 1:]
ints = set()
for f in eqf:
    ints |= set(re.findall(re.escape(F) + r'\[([-0-9,]*)\]', open(f).read()))
old = []
for j in jobs:
    for m in re.finditer(r'sectors: \[(\d+)\], r: (\d+), s: (\d+), d: (\d+)', open(j).read()):
        old.append(tuple(int(x) for x in m.groups()))
old = sorted(set(old))
def covered(sec, r, s, d):
    return any((sec & S) == sec and r <= R and s <= Sm and d <= Dm for (S, R, Sm, Dm) in old)
unc = {}
for t in ints:
    a = [int(x) for x in t.split(',')]
    sec = sum(1 << i for i, x in enumerate(a) if x > 0)
    n = sum(1 for x in a if x > 0)
    d = sum(x - 1 for x in a if x > 0); s = -sum(x for x in a if x < 0)
    if not covered(sec, n + d + 1, s + 1, d + 1):
        unc.setdefault((sec, n), []).append((d, s, t))
nun = sum(len(v) for v in unc.values())
print('%s: integrals %d, old seed lines %d from %d job files; not covered %d in %d sectors' % (F, len(ints), len(old), len(jobs), nun, len(unc)))
if nun == 0:
    sys.exit(3)
lines = set()
for (sec, n), l in unc.items():
    pts = set((d, s) for d, s, t in l)
    for (d, s) in pts:
        if not any((d2, s2) != (d, s) and d2 >= d and s2 >= s for (d2, s2) in pts):
            lines.add((sec, n + d + 1, s + 1, d + 1))
open(kdir + '/targets', 'w').write(''.join('%s[%s]\n' % (F, t) for v in unc.values() for d, s, t in sorted(v)))
out = 'jobs:\n  - reduce_sectors:\n      reduce:\n'
for (sec, r, s, d) in sorted(lines):
    out += '        - {topologies: [%s], sectors: [%d], r: %d, s: %d, d: %d}\n' % (F, sec, r, s, d)
out += '      select_integrals:\n        select_mandatory_list:\n          - [%s, targets]\n      run_initiate: input\n      integral_ordering: 2\n' % F
open(kdir + '/job.yaml', 'w').write(out)
print('%s: supplement seed lines %d; max s %d, max d %d; sectors with 8, 7, 6, <= 5 lines: %s' % (
    F, len(lines), max(x[2] for x in lines), max(x[3] for x in lines),
    [sum(1 for (sec, n) in unc if n == 8), sum(1 for (sec, n) in unc if n == 7), sum(1 for (sec, n) in unc if n == 6), sum(1 for (sec, n) in unc if n <= 5)]))

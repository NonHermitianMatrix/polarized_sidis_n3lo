# find_missing_equations.py: Finds which integrals the equations of step 2 do not cover.
# find_missing_equations.py (2026-12-24) = y69_pre.py without the margin, in the coverage test and in the seed lines of the supplement.
# Reason (y80b_margin.py on the 84 families of tag l1 that have rows of the union run, i.e. old exports alone): with A = block integrals
# inside an old seed line with the margin, B = inside the line as it stands but not with the margin, C = outside every line, the union
# run reduces every cut integral to the keep list in all 49 families with C empty (37 of them have B non-empty, up to 593 integrals)
# and fails in 34 of the 35 families with C non-empty.  So Kira reduces the whole range of a seed line, its edge included; the margin
# made up to 600 integrals per family "not covered" and raised every supplement seed line by one numerator power and one dot, which is
# what the supplement spends its time on (F13, tag l1: one three-line subsector with numerator power 7 took more than 38 minutes).
# Here: covered = inside an old seed line (sector, lines + dots, power, dots); supplement lines = the Pareto points of the others as
# they stand.
# y69_pre.py (2026-12-24) = y68_pre.py that also writes <kira dir>/exports.txt: the smallest set (by size) of the old exports whose
# seed ranges cover every covered block integral.  Only these are read back by the selection step.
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
import os, glob, itertools
lines = {}
for j in jobs:
    lines[j] = sorted(set(tuple(int(x) for x in m.groups()) for m in re.finditer(r'sectors: \[(\d+)\], r: (\d+), s: (\d+), d: (\d+)', open(j).read())))
old = sorted(set(x for j in jobs for x in lines[j]))
def covered(ll, sec, r, s, d):
    return any((sec & S) == sec and r <= R and s <= Sm and d <= Dm for (S, R, Sm, Dm) in ll)
unc = {}; cov = dict((j, set()) for j in jobs)
for t in ints:
    a = [int(x) for x in t.split(',')]
    sec = sum(1 << i for i, x in enumerate(a) if x > 0)
    n = sum(1 for x in a if x > 0)
    d = sum(x - 1 for x in a if x > 0); s = -sum(x for x in a if x < 0)
    for j in jobs:
        if covered(lines[j], sec, n + d, s, d):
            cov[j].add(t)
    if not any(t in cov[j] for j in jobs):
        unc.setdefault((sec, n), []).append((d, s, t))
# y69: the smallest set of old exports (by bytes) whose seed ranges cover every covered block integral; only these are read
size = dict((j, sum(os.path.getsize(f) for f in glob.glob(os.path.dirname(j) + '/input_kira/' + F + '/*.kira.gz'))) for j in jobs)
allc = set().union(*cov.values()) if jobs else set()
best = None
for k2 in range(0, len(jobs) + 1):
    for sub in itertools.combinations(jobs, k2):
        if (set().union(*[cov[j] for j in sub]) if sub else set()) == allc:
            sz = sum(size[j] for j in sub)
            if best is None or sz < best[0]:
                best = (sz, sub)
open(kdir + '/exports.txt', 'w').write(''.join(os.path.basename(os.path.dirname(j)) + '\n' for j in best[1]))
print('%s: exports read: %s of %s; covered per export: %s' % (F, [os.path.basename(os.path.dirname(j)) for j in best[1]], len(jobs),
      [(os.path.basename(os.path.dirname(j)), len(cov[j]), size[j] >> 20) for j in jobs]))
nun = sum(len(v) for v in unc.values())
print('%s: integrals %d, old seed lines %d from %d job files; not covered %d in %d sectors' % (F, len(ints), len(old), len(jobs), nun, len(unc)))
if nun == 0:
    sys.exit(3)
lines = set()
for (sec, n), l in unc.items():
    pts = set((d, s) for d, s, t in l)
    for (d, s) in pts:
        if not any((d2, s2) != (d, s) and d2 >= d and s2 >= s for (d2, s2) in pts):
            lines.add((sec, n + d, s, d))
open(kdir + '/targets', 'w').write(''.join('%s[%s]\n' % (F, t) for v in unc.values() for d, s, t in sorted(v)))
out = 'jobs:\n  - reduce_sectors:\n      reduce:\n'
for (sec, r, s, d) in sorted(lines):
    out += '        - {topologies: [%s], sectors: [%d], r: %d, s: %d, d: %d}\n' % (F, sec, r, s, d)
out += '      select_integrals:\n        select_mandatory_list:\n          - [%s, targets]\n      run_initiate: input\n      integral_ordering: 2\n' % F
open(kdir + '/job.yaml', 'w').write(out)
print('%s: supplement seed lines %d; max s %d, max d %d; sectors with 8, 7, 6, <= 5 lines: %s' % (
    F, len(lines), max(x[2] for x in lines), max(x[3] for x in lines),
    [sum(1 for (sec, n) in unc if n == 8), sum(1 for (sec, n) in unc if n == 7), sum(1 for (sec, n) in unc if n == 6), sum(1 for (sec, n) in unc if n <= 5)]))

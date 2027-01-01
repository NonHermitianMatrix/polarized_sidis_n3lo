# write_kira_job.py: Writes the Kira job for the script above.
# write_kira_job.py <F> <kira dir> <extra.eqns> [<extra.eqns> ..] [--specs <job.yaml> ..]   (2026-12-24)
# Kira job for the IBP system of ONE block: targets = the integrals of the block's AMP equations, written as the list that Kira reads
# (select_mandatory_list: - [<F>, targets]); seeds = per sector the Pareto points (dots, numerator power) of the targets with a margin
# of one dot and one power (as write_amplitude_equations_transversity.wls / x87, notes item 161), plus the seed lines of the job files given after --specs
# (the existing exports of the family: sectors that the block reaches only through sector relations keep the depth they had there).
import sys, re
F, kdir = sys.argv[1], sys.argv[2]
rest = sys.argv[3:]
k = rest.index('--specs') if '--specs' in rest else len(rest)
eqf, jobs = rest[:k], rest[k + 1:]
ints = set()
for f in eqf:
    ints |= set(re.findall(re.escape(F) + r'\[([-0-9,]*)\]', open(f).read()))
if not ints:
    sys.exit('no integrals of ' + F)
need = {}
for t in ints:
    a = [int(x) for x in t.split(',')]
    sec = sum(1 << i for i, x in enumerate(a) if x > 0)
    n = sum(1 for x in a if x > 0)
    need.setdefault((sec, n), set()).add((sum(x - 1 for x in a if x > 0), -sum(x for x in a if x < 0)))
lines = set()
for (sec, n), l in need.items():
    for (d, s) in l:
        if not any((d2, s2) != (d, s) and d2 >= d and s2 >= s for (d2, s2) in l):
            lines.add((sec, n + d + 1, s + 1, d + 1))
own = len(lines)
for j in jobs:
    for m in re.finditer(r'sectors: \[(\d+)\], r: (\d+), s: (\d+), d: (\d+)', open(j).read()):
        lines.add(tuple(int(x) for x in m.groups()))
open(kdir + '/targets', 'w').write(''.join('%s[%s]\n' % (F, t) for t in sorted(ints)))
out = 'jobs:\n  - reduce_sectors:\n      reduce:\n'
for (sec, r, s, d) in sorted(lines):
    out += '        - {topologies: [%s], sectors: [%d], r: %d, s: %d, d: %d}\n' % (F, sec, r, s, d)
out += '      select_integrals:\n        select_mandatory_list:\n          - [%s, targets]\n      run_initiate: input\n      integral_ordering: 2\n' % F
open(kdir + '/job.yaml', 'w').write(out)
print('%s: targets %d in %d sectors; seed lines %d own + %d from %d job files; max s %d, max d %d' % (
    F, len(ints), len(need), own, len(lines) - own, len(jobs), max(x[2] for x in lines), max(x[3] for x in lines)))

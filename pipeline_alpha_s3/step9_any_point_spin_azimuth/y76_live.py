# y76_live.py <file with lines F[i1,..,i9]> <file with the non-trivial sector ids> (2026-12-24): the integrals in non-trivial sectors
# (x88g_ratsetup_family drops the others as scaleless), printed one per line.
import sys
nts = set(int(l.split()[0]) for l in open(sys.argv[2]) if l.strip())
for l in open(sys.argv[1]):
    l = l.strip()
    if not l:
        continue
    a = [int(x) for x in l[l.index('[') + 1:-1].split(',')]
    if sum(1 << i for i, x in enumerate(a) if x > 0) in nts:
        print(l)

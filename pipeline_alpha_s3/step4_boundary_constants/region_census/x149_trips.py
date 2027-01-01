# x149_trips (2026-12-08, notes item 193): from allch_e_local/kites_g.txt (x149_kitecensus): per master with >= 2 three-particle X-cuts,
# the cuts that are lambda = -2 facets at the census minimum (triple inside the facet's zero set of <= 4 lines) -> "XTRIP fam ix {{t1,t2,t3},..}";
# facets whose zero set is the kite (5 lines, two X-pairs + diagonal) -> "XKITE fam ix".  Appended to allch_e_local/pairs_S.txt (read by pairFile).
import re, ast, collections
tr = collections.defaultdict(set); kt = set()
for l in open('allch_e_local/kites_g.txt'):
    if not l.startswith('FACET'): continue
    m = re.match(r'FACET (\S+) (\d+) (\S+) ip (\S+) zero (\[.*?\]) pairs (\[.*?\]) trips (\[.*\])', l.strip())
    f, ix = m.group(1), m.group(3); Z = set(ast.literal_eval(m.group(5))); T = ast.literal_eval(m.group(7))
    if len(Z) == 5: kt.add((f, ix)); continue
    for t in T:
        if set(t) <= Z: tr[(f, ix)].add(tuple(sorted(t)))
out = ['XTRIP %s %s {%s}' % (f, ix, ','.join('{%d,%d,%d}' % t for t in sorted(v))) for (f, ix), v in sorted(tr.items())]
out += ['XKITE %s %s {}' % k for k in sorted(kt)]
open('allch_e_local/trips_g.txt', 'w').write('\n'.join(out) + '\n')
print(len(tr), 'masters with verified triples;', sum(1 for v in tr.values() if len(v) > 1), 'with several;', len(kt), 'kite masters')

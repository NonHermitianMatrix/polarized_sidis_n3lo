# todd_side_of_loop.py: T-odd terms: on which side of the cut the loop is, per diagram.
# todd_side_of_loop.py (2026-12-24): side of the loop in the ONE-loop forward diagrams e51_amps1_<ch>.m (distinct in/out momenta: left = pi, qi,
# ko; right = po, qo, ki; ko eliminated by momentum conservation), for the T-odd one-loop function (weights of y56_map1.wls).
# Loop lines = propagators with l1; the differences of their external parts do not depend on the routing.  Only left momenta in them:
# L (loop in the amplitude); only right: R (loop in the conjugate amplitude); none: A (the loop sees P only); both: X (the loop is cut).
# Same content function as y46d_orient.py.  usage: python3 -I todd_side_of_loop.py <amps file> <out file>
import re, sys, collections
SY = ['l1', 'pi', 'qi', 'ki', 'po', 'qo', 'ko']; EX = SY[1:]
def lin(s):
    d = dict.fromkeys(SY, 0)
    for m in re.finditer(r'([+-]?)(\d*)\*?([a-z]+\d?)', s):
        sg, n, v = m.groups()
        if v not in d: raise ValueError('symbol ' + v + ' in ' + s)
        d[v] += (-1 if sg == '-' else 1) * (int(n) if n else 1)
    return d
def sides(e): return ((e['pi'] + e['ko'], e['qi'] + e['ko']), (e['po'] + e['ki'], e['qo'] + e['ki']))
txt = open(sys.argv[1]).read()
pos = [m.start() for m in re.finditer(r'<\|\s*"Index"\s*->', txt)] + [len(txt)]
pat = collections.Counter(); rows = []
for a0, b0 in zip(pos[:-1], pos[1:]):
    e = re.sub(r'\s+', '', txt[a0:b0]); idx = int(re.match(r'<\|"Index"->(\d+)', e).group(1))
    cs = re.search(r'"Cuts"->\{(.*?)\},"Rank"', e).group(1)
    sizes = ''.join(sorted(set(n for n, body in re.findall(r'\{(\d),\{([^}]*)\}\}', cs))))
    props = [lin(x) for x in re.findall(r'PropagatorDenominator\[Momentum\[([^\],]*),D\],0\]', e)]
    loop = []
    for p in props:
        if p['l1'] == 0: continue
        if abs(p['l1']) != 1: raise ValueError('l1 coefficient in diagram %d' % idx)
        loop.append({k: p[k] * p['l1'] for k in EX})
    if not loop: raise ValueError('no loop line in diagram %d' % idx)
    left = right = False
    for c in loop[1:]:
        l, r = sides({k: c[k] - loop[0][k] for k in EX})
        left |= l != (0, 0); right |= r != (0, 0)
    cl = 'X' if left and right else 'L' if left else 'R' if right else 'A'
    if cl in 'LR' and '1' not in sizes: raise ValueError('diagram %d: loop on one side but no one-particle cut' % idx)
    pat[cl + ' (cuts ' + sizes + ')'] += 1; rows.append('%d: %s' % (idx, cl))
print(sys.argv[1].split('/')[-1], 'diagrams', len(rows), '| ' + '  '.join('%s %d' % kv for kv in sorted(pat.items())))
open(sys.argv[2], 'w').write('\n'.join(rows) + '\n')

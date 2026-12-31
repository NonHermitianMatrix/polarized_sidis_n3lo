# y226_table.py (2027-01-01): LaTeX rows of the F_L comparison at order as^3 from cl3_compare.log (y211_cmp.py); rule tp21, last column: change from the 17-node rule. usage: y226_table.py <log>
import re, sys
T = {}
for l in open(sys.argv[1]):
    m = re.match(r'(\w+)\s+(\w+)\s+nf\^(\d)\s+(\w+)\s+ours (\S+)\s+published (\S+)\s+ratio-1 (\S+)', l)
    if m: T.setdefault((m[1], m[2], int(m[3])), {})[m[4]] = (m[5], m[6], m[7])
ch = [('qq', '$q\\to q$'), ('qqbar', '$q\\to\\bar q$'), ('qp', "$q\\to q'$"), ('qpb', "$q\\to\\bar q'$"), ('qg', '$q\\to g$'), ('gq', '$g\\to q$'), ('gg', '$g\\to g$')]
co = {'e': '$e_q^2$', 'S2': "$\\sum e_f^2$", 'S1': '$e_q\\sum e_f$', 'S1S1': '$(\\sum e_f)^2$'}; cp = {'e': '$e_q^2$', 'S2': "$e_{q'}^2$", 'S1': "$e_qe_{q'}$"}
def f(x): return '%#.9g' % float(x)
def e(x): a, b = ('%.0e' % float(x)).split('e'); return '$%s\\times10^{%d}$' % (a, int(b))
out = []; worst = 0; n = 0
for c, name in ch:
    first = True
    for st in ('e', 'S2', 'S1', 'S1S1'):
        for a in range(3):
            if (c, st, a) not in T: continue
            r = T[c, st, a]; o, p, q = r['tp21']; n += 1; worst = max(worst, abs(float(q))); s17 = float(r['tp17'][0])/float(o)-1
            out.append('%s & %s%s & $%s$ & $%s$ & %s & %s\\\\' % (name if first else '', (cp if c in ('qp', 'qpb') else co)[st], ['', '$\\,N_f$', '$\\,N_f^2$'][a], f(o), f(p), e(q), e(s17))); first = False
print('\n'.join(out)); print('entries %d, worst %.1e' % (n, worst), file=sys.stderr)

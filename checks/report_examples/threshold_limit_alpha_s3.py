# threshold_limit_alpha_s3.py: the functions for s23 -> 0 against the closed coefficients of L0 ... L3
# threshold_limit_alpha_s3.py (2027-01-01): hats at O(alpha_s^3) on the line s = 61/20, t = s23 - 41/50 for s23 -> 0 against the closed coefficients of L_0 .. L_3 (hat_as3_dist.m, built from
# the published jet and soft functions; not used in the hats at s23 > 0).  Per power of Nf and per charge structure; N = 3.   Use: python3 threshold_limit_alpha_s3.py <folder with line_*.json>
import json, sys
src = open('threshold_numbers.py').read(); exec(src[:src.index("s,t=3,mpf(-1)/2")])
a = 1/(4*pi); s = mpf(61)/20; t = -mpf(41)/50; D = sys.argv[1]
def ev(ts, nf, d, e): return sum(mpf(c)*mpf(3)**i*mpf(8)**j for i, j, n, x, y, f, g, c in ts if (n, x, y, f, g) == (nf, d, e, 0, 0))
print('%-3s %-3s %-6s %18s %18s %11s %11s' % ('ch', 'F', 'struct', 's23*F at 1/12071', 'threshold', 'diff', 'at 1/757'))
for ch in ('qq', 'qg', 'gq'):
    b = txt.index('"H%s" -> <|' % ch); U = {k: arg(txt.index('"%s" -> {' % k, b)+len('"%s" -> ' % k)) for k in ('U1', 'U2')}
    for r in ('F1', 'F2'):
        F = txt.index('"%s" -> <|' % r, b); h0 = arg(txt.index('"H0" -> ', F)+8); h1 = arg(txt.index('"aH1" -> ', F)+9); v = {}
        for Nf in (0, 1, 2):
            u1 = [num(x, Nf, s, t) for x in split(U['U1'].strip()[1:-1])]; u2 = [num(x, Nf, s, t) for x in split(U['U2'].strip()[1:-1])]
            H0 = num(h0, Nf, s, t); H1 = num(h1, Nf, s, t); v[Nf] = [a*H1*x+a*a*H0*w for x, w in zip(u1, u2)]
        c2 = [(v[2][n]-2*v[1][n]+v[0][n])/2 for n in range(4)]; co = {0: v[0], 1: [v[1][n]-v[0][n]-c2[n] for n in range(4)], 2: c2}
        for nf, d, e, nm in ((0, 0, 0, '1'), (1, 0, 0, 'Nf'), (2, 0, 0, 'Nf^2'), (0, 1, 0, 'cm1'), (0, 0, 1, 'cm2')):
            row = []
            for q in (12071, 757):
                y = mpf(1)/q; R = json.load(open('%s/line_1o%d.json' % (D, q)))['results'][ch][r]; x = y*ev(R, nf, d, e)
                row.append((x, sum(co[nf][n]*log(y)**n for n in range(4)) if d+e == 0 else mpf(0)))
            (x, p), (x2, p2) = row
            if x == 0 and p == 0: continue
            print('%-3s %-3s %-6s %18s %18s %11s %11s' % (ch, r, nm, nstr(x, 10), nstr(p, 10), nstr(x/p-1, 3) if abs(p) > 1e-15 else '-', nstr(x2/p2-1, 3) if abs(p2) > 1e-15 else nstr(x2, 3)))

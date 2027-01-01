# test_rule_at_alpha_s2.py: test of the rule at O(alpha_s^2), where the exact answer is known
# test_rule_at_alpha_s2.py <tp17|tp21|tq21> <reg|end> (2026-12-31): the node rule (21 nodes) of the F_L line (x = 20/81, z = 323/405) tested on our O(as^2) hats: node sum against arXiv:2401.16281.
import sys, json, os; os.chdir(os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../published_alpha_s2')); sys.path.insert(0, '.')
RULE = sys.argv[1]; WHAT = sys.argv[2]; sys.argv = ['x', 'gg', '1', '1', '45']
exec(open('compare_FL.py').read().split("tm = time.time()")[0].split("ch, x, z =")[0])
from fractions import Fraction as Fr
x, z = mpf(20)/81, mpf(323)/405; s = (1-x)/x; Y = mpf(2501)/4050; t0 = -(1-z)*(1+s)
src = open('compare_FL.py').read(); a = src.index('def lo('); b = src.index('def integ('); exec(src[a:b])
W = json.load(open('../published_alpha_s3_FL/integration_rule/line_weights.json')); W = {k: W[k][RULE] for k in ('y', 'w')}; ys = [mpf(Fr(q).numerator)/Fr(q).denominator for q in W['y']]; ws = [mpf(q) for q in W['w']]
def node(H, **kw): return K*(2*pi)**2*Y*sum(w*FL(H(s, t0+y, y, **kw), 'Regular') for w, y in zip(ws, ys))
def node1(H, **kw):   # channels with s23 = 0 terms
    r0 = H(s, t0+mpf(10)**-34, mpf(10)**-34, **kw); L0, L1, De = (FL(r0, k) for k in ('L0', 'L1', 'Delta')); lm = log(Y)
    def g(y): r = H(s, t0+y, y, **kw); return FL(r, 'Regular')+(FL(r, 'L0')-L0)/y+(FL(r, 'L1')-L1)*log(y)/y
    return K*(2*pi)**2*(De+L0*lm+L1*lm**2/2+Y*sum(w*g(y) for w, y in zip(ws, ys)))
if WHAT == 'reg':
    for ch, n in (('qqbar', 'C2LQ2QB'), ('gg', 'C2LG2G')): v = node(Hat(ch)); print(ch, mp.nstr(v, 10), mp.nstr(pub(n), 10), 'ratio-1', mp.nstr(v/pub(n)-1, 3), flush=True)
    H = Hat('qqprime'); a = node(H, eq=1, eqp=0); b = node(H, eq=0, eqp=1); c = node(H, eq=1, eqp=1)-a-b
    for v, n in ((a, 'C2LQ2QP1'), (b, 'C2LQ2QP2'), (c, 'C2LQ2QP3')): print('qqprime', n, mp.nstr(v, 10), mp.nstr(pub(n), 10), 'ratio-1', mp.nstr(v/pub(n)-1, 3), flush=True)
else:
    for ch, n in (('qg', 'C2LQ2G'), ('gq', 'C2LG2Q')): v = node1(Hat(ch)); print(ch, mp.nstr(v, 10), mp.nstr(pub(n), 10), 'ratio-1', mp.nstr(v/pub(n)-1, 3), flush=True)
    v = node1(Hat('qq'), Nf=5); p = pub('C2LQ2QNS')+pub('C2LQ2QPS'); print('qq', mp.nstr(v, 10), mp.nstr(p, 10), 'ratio-1', mp.nstr(v/p-1, 3))

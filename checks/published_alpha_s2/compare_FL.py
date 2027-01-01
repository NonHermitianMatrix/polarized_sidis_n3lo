# compare_FL.py: F_L at O(alpha_s^2) against arXiv:2401.16281
# fl2.py (2026-12-30) <channel> <x> <z>: longitudinal O(as^2) coefficient function at x, z < 1: q_T integral of our closed hats against arXiv:2401.16281 (ancillary file).
# F_L = F2/x - 2 F1.  At fixed x, z:  s = (1-x)/x, t = s23 - (1-z)(1+s), 0 < s23 < (1-z) s; q_T -> 0 at the upper end.  Normalisation K fixed ONCE from C1LQ2Q = 4 C_F x z (order alphaS).
import sys, time
from read_published_functions import Form; from our_functions import *
mp.dps = int(sys.argv[4]) if len(sys.argv) > 4 else 25
ch, x, z = sys.argv[1], mpf(sys.argv[2]), mpf(sys.argv[3]); s = (1-x)/x; ymax = (1-z)*s; t0 = -(1-z)*(1+s)
def lo(ch, s, t):       # f1, f2 of the lowest order hat (report eq. LO), qq only
    v = 1+s+t; xh = 1/(1+s); f1 = -2*(s*s+t*t+2*v)/(s*t)+4*v/(1+s)**2; f2 = -4*xh*(s*s+t*t+2*v)/(s*t)+24*xh**3*v; return f1, f2
f1, f2 = lo('qq', s, t0); CF = mpf(4)/3; hatLO = CF/(2*pi**2)*(f2/x-2*f1)          # coefficient of alphaS delta(s23)
K = (4*CF*x*z/(2*pi))/hatLO                                                       # as/(2 pi) C1 = K * int ds23 hat
f = Form(__import__('os').environ.get('PUBLISHED_DIR', '/path/to/published')+'/arxiv_2401.16281/x/anc/ancillary.inc', x, z)
def pub(n): v, R = f.get(n); assert not f.bad, n; return v+sum(R.values())
def FL(r, k): return r['F2'][k]/x-2*r['F1'][k]
def integ(H, **kw):
    r0 = H(s, t0+mpf(10)**-34, mpf(10)**-34, **kw); L0, L1, De = (FL(r0, k) for k in ('L0', 'L1', 'Delta')); 
    def g(y):
        r = H(s, t0+y, y, **kw); return FL(r, 'Regular')+(FL(r, 'L0')-L0)/y+(FL(r, 'L1')-L1)*log(y)/y
    lm = log(ymax); cuts = sorted({c for c in (-(s+t0), 1-x) if 0 < c < ymax})      # 1 - x = s/(1+s): denominator zero that cancels between terms; nodes must not cluster there
    I = mp.quad(g, [0]+([ymax*mpf('0.437')] if all(abs(c/ymax-mpf('0.437')) > 0.01 for c in cuts) else [ymax*mpf('0.391')])+[ymax], maxdegree=6)
    return K*(2*pi)**2*(De+L0*lm+L1*lm**2/2+I)
tm = time.time(); out = []
if ch == 'qq':
    H = Hat('qq'); out = [('eq^2 NS+PS', integ(H, Nf=5), pub('C2LQ2QNS')+pub('C2LQ2QPS')), ('sum e_q\'^2', integ(H, Nf=5, other=1)-integ(H, Nf=5), pub('C2LQ2QPS'))]
elif ch == 'qqprime':
    H = Hat('qqprime'); a = integ(H, eq=1, eqp=0); b = integ(H, eq=0, eqp=1); c = integ(H, eq=1, eqp=1)-a-b; out = [('eq^2', a, pub('C2LQ2QP1')), ("eq'^2", b, pub('C2LQ2QP2')), ("eq eq'", c, pub('C2LQ2QP3'))]
else: out = [('all', integ(Hat(ch)), pub({'qqbar': 'C2LQ2QB', 'qg': 'C2LQ2G', 'gq': 'C2LG2Q', 'gg': 'C2LG2G'}[ch]))]
for n, a, b in out: print('%-8s x=%s z=%s  %-12s ours %-18s published %-18s ratio-1 %s' % (ch, mp.nstr(x, 4), mp.nstr(z, 4), n, mp.nstr(a, 12), mp.nstr(b, 12), mp.nstr(a/b-1, 3)), round(time.time()-tm), 's', flush=True)

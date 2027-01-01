# compare_FT.py: F_T at O(alpha_s^2) against arXiv:2401.16281
# ft2.py (2026-12-30) <channel> <x> <z>: transverse O(as^2) coefficient function at x, z < 1 from our closed hats: q_T integral with the leading small-q_T term subtracted for q_T^2 < q0^2 and
# added back as the cumulant of the published TMD functions (L^n -> (-ln q0^2)^n for n <= 2); against C2T of arXiv:2401.16281.  F_T = 2 F1.
import sys; sys.path.insert(0, '../small_qT_limit'); CH = sys.argv[1]; dp = int(sys.argv[4]) if len(sys.argv) > 4 else 20
src = open('compare_FL.py').read().split('tm = time.time()')[0]; exec(src); mp.dps = dp
import tmdlib2 as T; mp.dps = dp
C1 = f.get('C1TQ2Q')[0]; f1, f2 = lo('qq', s, t0); print('normalisation: F_T at order as, ours/published', mp.nstr(K*CF/(2*pi**2)*2*f1/(C1/(2*pi)), 12)); f = Form(__import__('os').environ.get('PUBLISHED_DIR', '/path/to/published')+'/arxiv_2401.16281/x/anc/ancillary.inc', x, z)
pdf = {k: T.split(v) for k, v in T.load('TMDPDF.m', 'TMDpdf', 'x', x, 5, 3).items()}; ff = {k: T.split(v) for k, v in T.load('TMDFF.m', 'TMDFF', 'z', z, 5, 3).items()}
pairs = {'qq': [('qq', 'qq')], 'qqbar': [], 'qg': [('qq', 'gq')], 'gq': [('qg', 'qq')], 'gg': [('qg', 'gq'), ('qg', 'gq')], 'qqprime': []}[CH]
poly = {}
for a, b in pairs:
    for n, c in T.mul(pdf[a][1], ff[b][1]).items(): poly[n] = poly.get(n, 0)+c/(4*pi)**2
q0 = min(mpf('0.5'), ymax/z*mpf('0.8')); lead = lambda q2: 2*(2/z)*T.ft(poly, q2) if poly else mpf(0)            # d^2 q_T density of F_T = 2 F1 = 2 (2/z) FT W
cum = 2*(2/z)*sum(c*(-log(q0))**n for n, c in poly.items())/pi if poly else mpf(0)      # int_{q2 < q0} dq2 of lead: int d^2q = pi int dq2
def FTr(r, k): return 2*r['F1'][k]
def integ(H, **kw):
    r0 = H(s, t0+mpf(10)**-34, mpf(10)**-34, **kw); L0, L1, De = (FTr(r0, k) for k in ('L0', 'L1', 'Delta')); yq = ymax-z*q0
    def h(y): r = H(s, t0+y, y, **kw); return FTr(r, 'Regular')+FTr(r, 'L0')/y+FTr(r, 'L1')*log(y)/y
    def g(y): r = H(s, t0+y, y, **kw); return FTr(r, 'Regular')+(FTr(r, 'L0')-L0)/y+(FTr(r, 'L1')-L1)*log(y)/y
    y1 = yq*mpf('0.437'); lm = log(y1); I = mp.quad(g, [0, y1], maxdegree=6)+De+L0*lm+L1*lm**2/2+mp.quad(h, [y1, yq], maxdegree=5)
    # q_T^2 < q0: y = ymax - z q2, dy = z dq2; variable q2 = q0 u^2
    I += mp.quad(lambda u: (h(ymax-z*q0*u*u)-lead(q0*u*u))*z*q0*2*u, [mpf('1e-7'), mpf('0.02'), mpf('0.3'), 1], maxdegree=6)
    return K*(2*pi)**2*(I+(z*cum if kw.get('main', True) else 0))
if __name__ == '__main__':
    tm = time.time(); out = []; H = Hat(CH)
    if CH == 'qq': out = [('eq^2 NS+PS', integ(H, Nf=5), pub('C2TQ2QNS')+pub('C2TQ2QPS'))]
    elif CH == 'qqprime':
        a = integ(H, eq=1, eqp=0); b = integ(H, eq=0, eqp=1); c = integ(H, eq=1, eqp=1)-a-b; out = [('eq^2', a, pub('C2TQ2QP1')), ("eq'^2", b, pub('C2TQ2QP2')), ("eq eq'", c, pub('C2TQ2QP3'))]
    else: out = [('all', integ(H), pub({'qqbar': 'C2TQ2QB', 'qg': 'C2TQ2G', 'gq': 'C2TG2Q', 'gg': 'C2TG2G'}[CH]))]
    for n, a, b in out: a = a.real; print('F_T %-8s x=%s z=%s  %-12s ours %-18s published %-18s ratio-1 %s' % (CH, mp.nstr(x, 4), mp.nstr(z, 4), n, mp.nstr(a, 12), mp.nstr(b, 12), mp.nstr(a/b-1, 3)), round(time.time()-tm), 's', flush=True)

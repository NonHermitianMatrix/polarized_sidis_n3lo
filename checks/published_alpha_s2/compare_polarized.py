# compare_polarized.py: polarized function at O(alpha_s^2) against arXiv:2510.00100
# compare_polarized.py <tag A|B> <x> <z> (2026-12-30): O(as^2) function G1 (polarized lepton, polarized incoming parton) from the one-loop blocks of the set EI at 24 values of s23 (polarized_function_at_point.wls -> pt2/<tag>_<n>.m)
# against arXiv:2510.00100.  Same normalisation constant K as fl2.py / ft2.py.  Quadrature test: the same 24 nodes for the unpolarized F_T of qqbar and gg against arXiv:2401.16281.
import sys, re, json, os; sys.path.insert(0, '../small_qT_limit'); tag, X, Z = sys.argv[1:4]
sys.argv = ['x', 'none', X, Z, '30']; exec(open('compare_FL.py').read().split('tm = time.time()')[0]); import tmdlib2 as T; from predictLL import hel; mp.dps = 30
from fractions import Fraction as Q; nd = json.load(open('polarized_points_%s.json' % tag)); num = lambda q: mpf(Q(q).numerator)/Q(q).denominator
g = Form(__import__('os').environ.get('PUBLISHED_DIR', '/path/to/published')+'/arxiv_2510.00100/x/anc/ancillary_pol_EW.inc', x, z)
def pubG(n): v, R = g.get(n); assert not g.bad; return v+sum(R.values())
r = x*z/((1-x)*(1-z)); ratio = (2*(x+z)+(x*x+z*z)/(x*z)*r)/((1-x)*(1-z)+(1+x*x*z*z)/(x*z)*r)          # F_LL/F_T at order as (0803.0227), equal to ours (z_bchk)
print('order as, ours/published: F_T', mp.nstr(K*CF/(2*pi**2)*2*f1/(f.get('C1TQ2Q')[0]/(2*pi)), 12), ' G1', mp.nstr(K*CF/(2*pi**2)*2*f1*ratio/(pubG('G1C1q2qM')/(2*pi)), 12))
def load(n):
    t = open('pt2/%s_%d.m' % (tag, n)).read(); t = re.sub(r'\\\n|\s+', '', t); t = re.sub(r'`[\d.]*', '', t).replace('*^', 'e').replace('^', '**'); o = {}
    for m in re.finditer(r'\{"(\w+)","(E\w)"\}->\{([^{}]*?),([^{}]*)\}', t): o[m.group(1), m.group(2)] = compile(re.sub(r'(?<![\w.*])(\d+\.?\d*(?:e-?\d+)?)', r'M("\1")', m.group(4)), 'e', 'eval')
    return o
def FLL(o, ch, y, **v):
    env = dict(M=mpf, SUNN=mpf(3), Nf=mpf(5), cm1=mpf(0), cm2=mpf(0)); env.update(v); ep, ek = (eval(o[ch, p], env) for p in ('EP', 'EK')); t = t0+y; b = z-(1+t)/2; return (ek-2*x*b*ep)*z/(z*(z-1-t))/(32*pi**3)
q0 = ymax/z; pdf = {k: T.split(v) for k, v in T.load('TMDPDF.m', 'TMDpdf', 'x', x, 5, 3).items()}; ff = {k: T.split(v) for k, v in T.load('TMDFF.m', 'TMDFF', 'z', z, 5, 3).items()}
dq = {k: v/10 for k, v in T.split(hel('dPDFMSb.m', 'dPDFMSb', 'x', x, 5)[1]['qg'])[1].items()}
def pol(a): return {n: 2*c/(4*pi)**2 for n, c in T.mul(a, ff['gq'][1]).items()}
def total(vals, p):
    I = mpf(0)
    for (S, tt, y, w), v in zip(nd, vals): q2 = (ymax-num(y))/z; I += mpf(w)*(v-(2*(2/z)*T.ft(p, q2) if p else 0))
    return K*(2*pi)**2*(I+(z*2*(2/z)*sum(c*(-log(q0))**n for n, c in p.items())/pi if p else 0))
for ch, n in (('qqbar', 'C2TQ2QB'), ('gg', 'C2TG2G')):
    H = Hat(ch); v = [2*(lambda r: r['F1']['Regular']+(r['F1']['L0']+r['F1']['L1']*log(num(y)))/num(y))(H(s, num(tt), num(y))).real for S, tt, y, w in nd]
    a = total(v, pol(pdf['qg'][1]) if ch == 'gg' else {}); print('quadrature test, F_T %-6s ours %-16s published %-16s ratio-1 %s' % (ch, mp.nstr(a, 11), mp.nstr(pub(n), 11), mp.nstr(a/pub(n)-1, 3)))
if os.path.exists('pt2/%s_1.m' % tag):
    L = [load(i+1) for i in range(len(nd))]; F_ = lambda ch, **k: [FLL(o, ch, num(e[2]), **k) for o, e in zip(L, nd)]; pr = lambda n, a, b: print('G1 %-14s ours %-18s published %-18s ratio-1 %s' % (n, mp.nstr(a, 12), mp.nstr(b, 12), mp.nstr(a/b-1, 3)))
    pr('qqbar', total(F_('qqbar'), {}), pubG('G1C2q2qbM')+pubG('G1C2q2qbMFcon')+pubG('G1C2q2qpM1')+pubG('G1C2q2qpM2')-pubG('G1C2q2qpMNoW3')); pr('gg', total(F_('gg'), pol(dq)), pubG('G1C2g2gM'))
    e0, e1, e2 = (total(F_('qp', **k), {}) for k in ({}, {'cm1': mpf(1)}, {'cm2': mpf(1)})); pr("q->q' eq^2", e0, pubG('G1C2q2qpM1')); pr("q->q' eq'^2", e2-e0, pubG('G1C2q2qpM2')); pr("q->q' eq eq'", e1-e0, pubG('G1C2q2qpMNoW3'))
    e0, e1, e2 = (total(F_('qpb', **k), {}) for k in ({}, {'cm1': mpf(1)}, {'cm2': mpf(1)})); pr("q->qb' eq'^2", e2-e0, pubG('G1C2q2qpM2')); pr("q->qb' eq^2", e0, pubG('G1C2q2qpM1')); pr("q->qb' eq eq'", e1-e0, -pubG('G1C2q2qpMNoW3'))

# tmd_factorization_polarized.py: prediction for one or two polarized partons
# tmd_factorization_polarized.py <s23 num> <s23 den> (2026-12-29): leading-power prediction at small q_T of the structure functions with one or two polarized partons, (s,t) = (61/20,-13/25).
# EI: polarized lepton, incoming parton polarized (Delta f x D); EO: detected parton polarized (f x Delta D); HH: both (Delta f x Delta D).  As tmdlib2.predict, with the helicity
# matching functions in MSbar of arXiv:2509.01655 (anc/dPDFMSb.m, dFFMSb.m); flavour decomposition of its readme, Eqs. (1)-(6): f_qq^v = (f+ + f-)/2, f_qqb^v = (f+ - f-)/2, f_qq' = f_qqb' = ps/(2 Nf).
import sys, re, json
from mpmath import mp, mpf, nstr, log, zeta, pi
import tmd_factorization as T
from tmd_factorization import HPL, P, load, split, mul, lin, ft
ANC2 = __import__('os').environ.get('PUBLISHED_DIR', '/path/to/published')+'/arxiv_2509.01655/x/anc/'
class Any0(P): pass
def loadh(fn, name, var, x, nf, N=3):
    t = open(ANC2 + fn).read(); H = HPL(x); x = mpf(x); out = {}; CF = (mpf(N)**2-1)/(2*N)
    env = {'H': lambda *a: H(*a[:-1]), 'delta': lambda a: mpf(0), 'plusD': lambda n, a: log(a)**int(n)/a, 'zeta': lambda n: zeta(int(n)), 'M': mpf, 'CA': mpf(N), 'CF': CF, 'TF': mpf(1)/2,
           'Nf': mpf(nf), 'Lh': mpf(0), 'Pi': pi, 'dabc2': mpf(0), 'd2abc': mpf(0), 'nc': mpf(N), 'Nc': mpf(N), 'NA': mpf(N*N-1), 'as_': P({(1, 0): mpf(1)}), 'Lp': P({(0, 1): mpf(1)}), var: x}
    parts = re.split(name + r'\["([^"]+)"\]\s*=', t)
    for k, e in zip(parts[1::2], parts[2::2]):
        if k == 'dabc2': continue
        e = cut3(e.strip().rstrip(';').replace('\n', ' '))
        e = e.replace('[', '(').replace(']', ')').replace('^', '**'); e = re.sub(r'\bas\b', 'as_', e); e = re.sub(r'(?<![\w.])(\d+)(?![\w.])', r'M(\1)', e); out[k] = eval(e, env)
    return out
def cut3(e):                      # drop the top-level terms with as^3 (not needed, 90 % of the files)
    ts = []; d = 0; i0 = 0; q = 0
    for i, c in enumerate(e):
        if c in '([': d += 1
        elif c in ')]': d -= 1
        elif c in '+-' and d == 0 and i > i0 and e[:i].rstrip()[-1:] not in '*/^': ts.append(e[i0:i]); i0 = i
    ts.append(e[i0:]); return ' '.join(x for x in ts if not re.match(r'^[+-]?\s*(\d+\*)?as\^3\b', x.strip()))
def hel(fn, name, var, x, nf):    # -> functions per flavour, orders 1, 2
    a = loadh(fn, name, var, x, nf); g = {}
    h = lambda p, c: P({k: v*c for k, v in p.d.items()})
    pp, mm, ps = a['+'], a['-'], a['qq'] - a['+']; sea = h(ps, 1/(2*mpf(nf)))
    g['v'] = h(pp + mm, mpf(1)/2); g['vb'] = h(pp - mm, mpf(1)/2); g['sea'] = sea
    for k in ('gg', 'gq', 'qg'): g[k] = a[k]
    return a, g
if __name__ == '__main__':
    x, z = mpf(sys.argv[1]), mpf(sys.argv[2])
    for lab, uf, un, var, hf, hn, w in (('PDF', 'TMDPDF.m', 'TMDpdf', 'x', 'dPDFMSb.m', 'dPDFMSb', x), ('FF', 'TMDFF.m', 'TMDFF', 'z', 'dFFMSb.m', 'dFFMSb', z)):
        for nf in (1, 2):
            u = load(uf, un, var, w, nf); a, g = hel(hf, hn, var, w, nf)
            qb, qp, qbp = (('qqb', 'qqp', 'qqbp') if lab == 'PDF' else ('qbq', 'qpq', 'qbpq'))
            up = u['qq'] - u[qp] + (u[qb] - u[qbp]); um = u['qq'] - u[qp] - (u[qb] - u[qbp])
            r = lambda p, q: nstr(max([abs((p - q).d[k]) for k in (p - q).d] or [0]), 3)
            print(lab, 'nf', nf, ': helicity "-" against unpolarized "+" :', r(a['-'], up), '; helicity "+" against unpolarized "-" :', r(a['+'], um), '; largest', nstr(max(abs(v) for v in up.d.values()), 4))
            for k in ('gg', 'gq', 'qg', 'qq'): print('   ', k, {o: nstr(v, 8) for o, v in sorted(a[k].d.items())})
            print('    unpolarized', {k: nstr(u[k].d.get((1, 1), 0), 8) for k in ('gg', 'gq', 'qg')})

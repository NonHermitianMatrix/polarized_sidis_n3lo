# c11_newchannels.py: rows of the report tables for q -> q', q -> qbar' (N = 3) from hatqo_<pt>.m (argument HH_<pt>: helicity, hatqoHH_<pt>.m); labels cm1 = r, cm2 = r^2, r = e_q'/e_q
import sys, os; sys.path.insert(0, '.'); T = os.path.join(os.path.dirname(os.path.abspath(__file__)), '../detector_test/nnlo/tmdcheck/'); os.chdir(T); pts = sys.argv[1:]; sys.argv = sys.argv[:1]
exec(open('compareqo.py').read()); s = lambda x: ('%s' % nstr(x, 12, strip_zeros=False))
def term(x, lab): v = s(x); return (v if v[0] == '-' else '+'+v)+(r'\,'+lab if lab else '')
for pt in pts:
    n = load('hatqo%s%s.m' % ('' if pt[:3] == 'HH_' else '_', pt)); print('%', pt)
    for ch, tex in (('qp', "$qq'$"), ('qpb', r"$q\bar q'$")):
        for r in ('F1', 'F2'):
            c = expr(n, ch, r); g = lambda nf, a, b: f(c, 3, nf, a, b); z, z1 = g(0, 0, 0), g(1, 0, 0)-g(0, 0, 0)
            a, a1 = g(0, 1, 0)-z, g(1, 1, 0)-g(0, 1, 0)-z1; b, b1 = g(0, 0, 1)-z, g(1, 0, 1)-g(0, 0, 1)-z1
            body = term(z, '').lstrip('+')+term(z1, 'N_f')+'+r\\,('+term(a, '').lstrip('+')+term(a1, 'N_f')+')'; tail = '+r^2(' + term(b, '').lstrip('+')+term(b1, 'N_f')+')'
            print(r"%s & $\widehat F_%s$ & $%s$\\" % (tex if r == 'F1' else '', r[1], body)); print(r" & & $\quad%s$\\%s" % (tail, '[2pt]' if r == 'F2' and ch == 'qp' else ''))

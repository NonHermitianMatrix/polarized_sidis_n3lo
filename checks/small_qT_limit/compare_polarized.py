# compare_polarized.py: comparison, polarized
# compare_polarized.py <log of structure_functions.wls> <predLL json> (2026-12-29): structure functions at small q_T against the frozen predictions of predict_polarized.py.
# F_T (UU; HH) and F_LL (EI = incoming, EO = detected parton polarized) = 2 x predicted value (F1 = F_T/2), no other factor.
# Note (2026-12-29): the first version, written before the results, had an extra factor -1 for a detected antiquark in EO and HH.  It was wrong: the frozen prediction file itself
# has the physical signs (its one-line parts satisfy EO = -EI, HH = -UU for q -> qbar, as helicity conservation requires, and so do our blocks).  The prediction file is unchanged.
import re, sys, json
from mpmath import mpf, nstr
t = open(sys.argv[1], errors='replace').read().replace('\0', '').replace('"', ''); pr = json.load(open(sys.argv[2])); B = {}
def poly(e):
    e = re.sub(r'`[\d.]*', '', e).replace('*^', 'e'); r = {}
    for sg, term in re.findall(r'([+-]?)\s*((?:[^+\-\s]|(?<=e)-|(?<=\^)-)+)', e):
        c = mpf(1); m = []
        for f in term.split('*'):
            if re.match(r'^[\d.]+(e-?\d+)?$', f): c *= mpf(f)
            elif f: m.append(f)
        k = '*'.join(sorted(m)) or '1'; r[k] = r.get(k, 0) + (-c if sg == '-' else c)
    return r
for m in re.finditer(r'^== (.*?) (\w+): InputForm\[<\|(.*?)\|>\]', t, re.M): B[(m.group(1), m.group(2))] = {k: poly(v) for k, v in re.findall(r'(\w+) -> (.*?)(?=, \w+ -> |$)', m.group(3))}
nm = {'UU': ('UU', 'FT'), 'HH': ('HH', 'FT'), 'EI': ('polarized lepton, incoming parton', 'FLL'), 'EO': ('polarized lepton, detected parton', 'FLL')}
print('%-4s %-6s %-7s %-20s %-20s %s' % ('set', 'chan', 'term', 'result', '2 x prediction', 'result/prediction - 1')); worst = {}
for k, (v0, v1) in pr.items():
    s, c, w = k.split(); b, o = nm[s]
    if (b, c) not in B: print(s, c, 'missing'); continue
    sg = 1
    for term, p in ((w, v0), ('Nf' if w == '1' else 'Nf*'+w, v1)):
        p = 2*sg*mpf(p); r = B[(b, c)][o].get(term, mpf(0))
        if abs(p) < mpf(10)**-30: continue
        d = r/p-1; worst.setdefault((s, term), []).append((abs(d), c)); print('%-4s %-6s %-7s %-20s %-20s %s' % (s, c, term, nstr(r, 9), nstr(p, 9), nstr(d, 3)))
print('largest relative difference:', {'%s %s' % k: '%s (%s)' % (nstr(max(v)[0], 3), max(v)[1]) for k, v in worst.items()})

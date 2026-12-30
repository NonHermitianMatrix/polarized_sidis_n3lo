# y16b_guard.py <suffix> .. (2026-12-23) = y16_guard.py with, per lost cut integral, its relation to the family's lists:
# P = production master (Kfam/<F>_sl.m), S = its sector (set of positive lines) holds a discontinuity master, - = neither.
import sys, re, os
D = '/path/to/workdir/detector_test/nnlo/'
cuts = {}
for l in open(D + 'logs_x01/x269b_tmp/gcuts.txt'):
    p = l.split()
    if len(p) >= 3: cuts[p[0]] = [set(int(c) for c in x) for x in p[3:]]
fams = [l.strip() for l in open(D + 'fams_all.txt') if l.strip()]
def masters(path, F):
    if not os.path.isfile(path): return None
    t = re.sub(r'\s', '', open(path).read())
    m = re.search(r'"Masters"->\{(.*?)\}', t)
    return re.findall(F + r'\[[-0-9,]*\]', m.group(1)) if m else None
pos = lambda m, F: frozenset(i + 1 for i, x in enumerate(m[len(F) + 1:-1].split(',')) if int(x) > 0)
for suf in sys.argv[1:]:
    for F in fams:
        d = D + 'kf/' + F + '_' + suf + '/'
        if not os.path.isfile(d + 'masters_amp.txt'): continue
        keep = set(re.findall(r'CO\[\*,(' + F + r'\[[-0-9,]*\])\]', open(d + 'keep_E.txt').read()))
        allm = re.findall(F + r'\[[-0-9,]*\]', open(d + 'masters_amp.txt').read())
        if len(allm) > 2000: print('%s_%s: %d integrals before the restriction (no system?)' % (F, suf, len(allm))); continue
        prod = masters(D + 'Kfam/' + F + '_sl.m', F); disc = masters(D + 'Kfam/' + F + '_sl_disc.m', F) or []
        dsec = set(pos(m, F) for m in disc)
        out = []
        for m in allm:
            if m in keep: continue
            p = pos(m, F)
            if any(c <= p for c in cuts.get(F, [])):
                out.append(m[len(F):] + ('P' if prod and m in prod else '') + ('S' if p in dsec else '') + ('-' if not ((prod and m in prod) or p in dsec) else ''))
        if out: print('%s_%s (production list %s, disc %d): %s' % (F, suf, len(prod) if prod else 'none', len(disc), ' '.join(out)))

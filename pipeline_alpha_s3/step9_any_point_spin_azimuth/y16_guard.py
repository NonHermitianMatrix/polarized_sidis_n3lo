# y16_guard.py <suffix> [<suffix> ..] (2026-12-23): for every dir kf/<F>_<suffix> with a master list of the amplitude before the
# restriction to the kept masters (masters_amp.txt, written by y12c_k.sh / y12d_k.sh), list the integrals that contain a cut of the
# family (logs_x01/x269b_tmp/gcuts.txt) and are NOT kept: their discontinuity would be lost (F93_g2P, gg PP, 2026-12-23).
import sys, re, os
D = '/path/to/workdir/detector_test/nnlo/'
cuts = {}
for l in open(D + 'logs_x01/x269b_tmp/gcuts.txt'):
    p = l.split()
    if len(p) >= 3: cuts[p[0]] = [set(int(c) for c in x) for x in p[3:]]
fams = [l.strip() for l in open(D + 'fams_all.txt') if l.strip()]
for suf in sys.argv[1:]:
    nd = 0; bad = 0; nolist = []
    for F in fams:
        d = D + 'kf/' + F + '_' + suf + '/'
        if not os.path.isfile(d + 'masters_amp.txt'):
            if os.path.isdir(d): nolist.append(F)
            continue
        nd += 1
        keep = set(re.findall(r'CO\[\*,(' + F + r'\[[-0-9,]*\])\]', open(d + 'keep_E.txt').read()))
        lost = []
        for m in re.findall(F + r'\[[-0-9,]*\]', open(d + 'masters_amp.txt').read()):
            if m in keep: continue
            pos = set(i + 1 for i, x in enumerate(m[len(F) + 1:-1].split(',')) if int(x) > 0)
            if any(c <= pos for c in cuts.get(F, [])): lost.append(m)
        if lost: bad += 1; print('%s_%s: %d cut integrals not kept: %s' % (F, suf, len(lost), ' '.join(lost[:6])))
    print('suffix %s: dirs with a master list %d, with lost cut integrals %d; dirs without a list: %s' % (suf, nd, bad, ' '.join(nolist)))

#!/usr/bin/env python3
# write_threshold_distributions.py: writes results/alpha_s3/threshold_distributions.m
# write_threshold_distributions.py (2026-12-23): writes hat_as3_dist.m from the pickle of threshold_coefficients.py.
#   L_n^(3) = (alphaS/(4 Pi)) aH1 U1[n] + (alphaS/(4 Pi))^2 H0 U2[n],  n = 0..3   (coefficients of [ln^n(s23/B)/s23]_+ at O(alpha_s^3))
#   Delta^(3) = (alphaS/(4 Pi)) aH1 UD1 + (alphaS/(4 Pi))^2 H0 UD2 + (alphaS/(4 Pi))^2 (H2 + H0 (c2J + c2S))   (last bracket not in this file)
#   H0 = Born coefficient (O(alpha_s)), aH1 = Delta^(2) - (alphaS/(4 Pi)) H0 UD1 = one-loop hard function times alphaS/(4 Pi).
# usage: python3 write_threshold_distributions.py <pickle> <out.m>
import pickle, sys, re, sympy as sp
sys.path.insert(0, '/path/to/project/detector_test/nnlo')
import threshold_coefficients as y
d = pickle.load(open(sys.argv[1], 'rb')); out = d['out']; LOGS = d['LOGS']
names = {'lB': 'Log[B]', 'lmu': 'Log[mu]', 'lQ': 'Log[Q]', 'lmt': 'Log[-t]', 'ls': 'Log[s]', 'lu': 'Log[Q^2 + s + t]', 'lQs': 'Log[Q^2 + s]',
         'z2': 'Zeta[2]', 'z3': 'Zeta[3]', 'z4': 'Zeta[4]', 'P': 'Pi', 'N': 'SUNN'}
for raw, sym in LOGS.items():
    names[sym] = raw.replace('LG[', 'Log[').replace('LI[', 'PolyLog[')
def mma(e):
    t = sp.mathematica_code(e)
    return re.sub(r'\b(' + '|'.join(sorted(names, key=len, reverse=True)) + r')\b', lambda m: names[m.group(1)], t)
gens = [y.lB, y.lmu, y.lQ, y.lmt, y.ls, y.lu, y.lQs] + [sp.Symbol(v) for v in LOGS.values()]
def tidy(e):
    c = sp.collect(sp.expand(e), gens, evaluate=False)
    return sum(k * sp.factor(sp.cancel(sp.together(v))) for k, v in c.items())
def poly(e):
    return sp.collect(sp.expand(e), [y.lB, y.lmu, y.lmt, y.ls, y.lu], func=sp.factor)
parts = []
for ch, (jk, Cs, lead) in y.CHAN.items():
    j1, j2 = y.jet(jk, y.LJ); s1, s2 = y.soft(Cs, y.LS)
    D1, U1 = y.dist(j1 + s1); D2, U2 = y.dist(j2 + s2 + j1 * s1)
    ent = []
    for F in ('F1', 'F2'):
        pr = [k for k in out if k[0] == ch and k[1] == F]
        body = ', '.join('%s -> <|"H0" -> %s, "aH1" -> %s|>' % (k[2], mma(out[k]['H0']), mma(tidy(out[k]['aH1']))) for k in pr)
        ent.append('"%s" -> <|%s|>' % (F, body))
    parts.append('"%s" -> <|"U1" -> {%s}, "U2" -> {%s}, "UD1" -> %s, "UD2" -> %s, %s|>' % (
        ch, ', '.join(mma(poly(u)) for u in U1), ', '.join(mma(poly(u)) for u in U2), mma(poly(D1)), mma(poly(D2)), ', '.join(ent)))
    print(ch, 'written', flush=True)
head = ('"Form" -> "O(alphaS^3) distribution terms at s23 -> 0, a = alphaS/(4 Pi): L_n = a aH1 U1[[n+1]] + a^2 H0 U2[[n+1]] is the coefficient of '
        '[Log[s23/B]^n/s23]_+ (n = 0..3, plus distributions on [0, B]); Delta = a aH1 UD1 + a^2 H0 UD2 + a^2 (H2 + H0 (c2J + c2S)), '
        'the last bracket (two-loop hard function and two-loop jet and soft constants) is not in this file. H0 = Born coefficient, '
        'aH1 = one-loop hard function times a (from the O(alphaS^2) Delta). Spin pairs as in the O(alphaS^2) hat files. '
        'Channels without a Born term (Hqqbar, Hqqprime, Hgg) have no plus distributions at this order."')
open(sys.argv[2], 'w').write('<|' + head + ',\n' + ',\n'.join(parts) + '|>\n')

#!/usr/bin/env python3
"""Values of the O(alpha_s^3) structure functions from the tables in alpha_s3/tables/.

    python3 evaluate_alpha_s3.py                         list of the tables (points)
    python3 evaluate_alpha_s3.py <table>                 list of the entries of a table
    python3 evaluate_alpha_s3.py <table> <entry> [Nf=5] [N=3] [cm1=-1/2] [cm2=7/4] [muF2=1] [muR2=1]
    python3 evaluate_alpha_s3.py base_point qq_UU
    python3 evaluate_alpha_s3.py s23_3o10_hats UU/qq Nf=5 muF2=4 muR2=4

Units: Q = 1, alpha_s^3 e_q^2, with alpha_s = alpha_s(muR).  muF2, muR2 are mu^2/Q^2.
cm1 = sum over the other quark flavours of e_f/e_q, cm2 = the same sum of (e_f/e_q)^2
(default: incoming up quark and five flavours).  For q -> q' and q -> qbar' (entries qp, qpb):
cm1 = r, cm2 = r^2 with r = e_q'/e_q.
"""
import glob, json, math, os, sys
from fractions import Fraction
D = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'alpha_s3', 'tables')

def value(terms, N=3, Nf=5, cm1=-0.5, cm2=1.75, muF2=1, muR2=1):
    """sum of c N^a (N^2-1)^b Nf^i cm1^j cm2^k LF^l LR^m, LF = ln(muF2/Q^2), LR = ln(muR2/muF2)"""
    x = (N, N*N-1, Nf, cm1, cm2, math.log(muF2), math.log(muR2/muF2))
    return math.fsum(float(t[7])*math.prod(float(b)**n for b, n in zip(x, t)) for t in terms)

def load(name):
    f = glob.glob(os.path.join(D, '**', name + '.json'), recursive=True)
    if not f: sys.exit('no table ' + name)
    return json.load(open(f[0]))

def entries(d, path=()):
    """all lists of terms, as (path, terms)"""
    if isinstance(d, dict):
        for k, v in d.items(): yield from entries(v, path + (k,))
    else: yield path, d

if __name__ == '__main__':
    a = sys.argv[1:]
    if not a:
        print(__doc__)
        for f in sorted(glob.glob(os.path.join(D, '**', '*.json'), recursive=True)):
            d = json.load(open(f)); print('%-34s s, t, s23 = %-36s %s' % (os.path.basename(f)[:-5], ', '.join(d['point']), d['content']))
        sys.exit()
    d = load(a[0]); E = ['/'.join(p) for p, _ in entries(d['results'])]
    if len(a) == 1: print('\n'.join(sorted({e.rsplit('/', 1)[0] for e in E}))); sys.exit()
    o = {k: float(Fraction(v)) for k, v in (x.split('=') for x in a[2:])}
    hit = [(p, t) for p, t in entries(d['results']) if '/'.join(p).startswith(a[1] + '/')]
    if not hit: sys.exit('no entry ' + a[1])
    for p, t in hit: print('%-30s % .11g' % ('/'.join(p), value(t, **o)))

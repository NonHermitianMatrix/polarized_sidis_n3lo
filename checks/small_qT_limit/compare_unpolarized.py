# compare_unpolarized.py: comparison, unpolarized
# compare2.py: as compare.py, for the layout  "ch    ""F1""  ""monomial  ""value"  written by the present sum script; two points, delta*difference
import re, json
from mpmath import mp, mpf, nstr, log
mp.dps=40
def read(fn):
    r={}
    for l in open(fn):
        m=re.match(r'^"(gg|gq|qg|qqbar|qq)\s+""(F[12])""\s+""(.*?)\s*""(-?[\d.]+(?:e-?\d+)?)"',l)
        if m: r['%s %s %s'%(m.group(1),m.group(2),m.group(3).replace(' ','*'))]=mpf(m.group(4))
    return r
A=read('fhat_61o20_m13o25_317o200.txt'); B=read('fhat_61o20_m13o25_158599o100000.txt')
pa=json.load(open('prediction_unpolarized_317o200.json')); pb=json.load(open('prediction_unpolarized_158599o100000.json'))
print('%-14s %-18s %-12s %-12s | %-18s %-12s %-12s'%('structure','value 1e-3','rel.diff','d*diff','value 1e-5','rel.diff','d*diff'))
for k in sorted(set(A)|set(pa)):
    a,b=A.get(k),B.get(k); p,q=mpf(pa.get(k,0)),mpf(pb.get(k,0))
    if a is None or b is None: print(k,'missing',a,b); continue
    print('%-14s %-18s %-12s %-12s | %-18s %-12s %-12s'%(k,nstr(a,10),nstr(a/p-1,4) if p else '(pred 0)',nstr((a-p)/1000,5),nstr(b,12),nstr(b/q-1,4) if q else '(pred 0)',nstr((b-q)/100000,5)))

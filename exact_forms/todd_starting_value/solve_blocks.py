# solve_blocks.py: rational solutions of every block at leading order
# solve_blocks.py (2026-12-31): the absorptive masters of F12 on the line (s,t)=(3,-1/2), y = s23, solved order by order in eps, class by class:
#   A(M) = pi * Sum_lam y^(lam eps) N_lam(y,eps), lam in {-3,-1}, N_lam Laurent at y=0; coefficients rational, words G(a1..an;y), letters rational
import sympy as sp, pickle, sys, itertools
from mpmath import mp, mpf, pslq, pi, log, polylog, zeta
from block_system import *
sys.setrecursionlimit(10000); mp.dps=110
R=sp.Rational
def ts(ex,lo,hi):   # Laurent coefficients in e of a rational function of (y,e)
    ex=sp.together(ex); n,dn=sp.fraction(ex); n=sp.Poly(n,e); dn=sp.Poly(dn,e)
    nc={m[0]:c for m,c in n.terms()}; dc={m[0]:c for m,c in dn.terms()}; v=min(dc); out={}; L=hi+v
    q={}
    for k in range(0,L+1):
        q[k]=sp.together((nc.get(k,0)-sum(q[j]*dc.get(v+k-j,0) for j in range(0,k)))/dc[v]); 
        if q[k]!=0: out[k-v]=sp.factor(q[k])
    return out
need=set(m for m in use if cat(m)!='prod')|{(1,1,1,1,1,0,0,1,0),(0,1,0,1,1,1,1,1,0),(0,1,0,1,1,0,0,1,0)}
todo=list(need)
while todo:
    m=todo.pop()
    for x in row[m]:
        if nz(x) and x not in need: need.add(x); todo.append(x)
order=sorted(need,key=lambda v:(sum(i>0 for i in v),v))
B={m:{x:sp.factor(P(v).subs(d,4-2*e)) for x,v in row[m].items() if x in need} for m in order}
if __name__=='__main__':
    for (a,b) in (((0,1,0,1,1,0,1,0,1),(-1,1,0,1,1,0,1,0,1)),((1,1,0,1,1,0,1,1,1),(1,1,-1,1,1,0,1,1,1))):
        for i in (a,b):
            for j in (a,b): print(i,j,sp.apart(B[i].get(j,sp.Integer(0)).subs(e,0),y))
    neg={(m,x):min(ts(v,0,0) or [0]) for m in order for x,v in B[m].items()}
    print('eps poles in the matrix:',[k for k,v in neg.items() if v<0]); print('denominator letters:',set(f for m in order for v in B[m].values() for f,_ in sp.factor_list(sp.fraction(v)[1])[1]))
    pickle.dump((order,B),open('B.pkl','wb'))

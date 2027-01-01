# constant_term_at_zero.py: constant term of a solution at s23 = 0
# value at y -> 0 (coefficient of y^0 of the Laurent expansion) of an element; pole part must be reported
import sympy as sp
from solve_in_polylogarithms import LET,y,R
from functools import lru_cache
NN=8
@lru_cache(None)
def wt(w):
    if not w: return tuple([R(1)]+[R(0)]*NN)
    inner=wt(w[1:]); 
    if w[0]=='0': return tuple([R(0)]+[inner[k]/k for k in range(1,NN+1)])
    l=sp.Poly(sp.series(LET[w[0]],y,0,NN+1).removeO(),y).all_coeffs()[::-1]; l+= [R(0)]*(NN+1-len(l))
    return tuple([R(0)]+[sum(l[j]*inner[k-1-j] for j in range(k))/k for k in range(1,NN+1)])
def laurent(f):
    out={}
    for (c,w),r in f.items():
        nu,de=sp.fraction(sp.together(r)); v=min(m[0] for m,_ in sp.Poly(de,y).terms()); de2=sp.cancel(de/y**v)
        s=sp.Poly(sp.series(nu/de2,y,0,v+1).removeO(),y); co=[s.coeff_monomial(y**i) for i in range(v+1)]; ww=wt(w)
        for o in range(-v,1): out[(o,c)]=out.get((o,c),0)+sum(co[i]*ww[o+v-i] for i in range(0,o+v+1))
    return {k:x for k,x in out.items() if x!=0}

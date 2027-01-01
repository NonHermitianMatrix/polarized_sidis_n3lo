# fewest_dilogarithms.py: reduces the number of dilogarithms
"""gexact.pkl -> fewest dilogarithms (arguments in (0,1/2]) with Li2(z)+Li2(z/(z-1)) = -ln^2(1-z)/2 and Li2(z)+Li2(1-z) = zeta2 - ln z ln(1-z)"""
import pickle, sympy as sp
from mpmath import mp, mpf, polylog, log, pi
mp.dps=90; R=sp.Rational; res=pickle.load(open('gexact.pkl','rb'))
L=lambda q: sum(e*sp.Symbol('L%d'%p,positive=True) for p,e in {**sp.factorint(sp.Abs(q).p),**{p:-e for p,e in sp.factorint(sp.Abs(q).q).items()}}.items() if p>1)
z2=sp.Symbol('z2')
def li(z):
    if z==1: return z2
    if z==-1: return -z2/2
    if z<0: return -li(z/(z-1))-L(1-z)**2/2
    if z>R(1,2): return z2-L(z)*L(1-z)-li(1-z)
    return sp.Symbol('Li_%d_%d'%(z.p,z.q))
out={}
for k in res:
    e=0
    for kk,v in res[k].items():
        t=R(v)
        for a in kk: t*= li(R(a[1])) if isinstance(a,tuple) else z2 if a=='z2' else sp.Symbol(a.replace('l','L') if a[0]=='l' else a,positive=True)
        e+=t
    out[k]=sp.expand(e)
def val(e,li2=lambda z:polylog(2,z)):
    s={}
    for x in e.free_symbols:
        n=x.name; s[x]= pi**2/6 if n=='z2' else li2(mpf(n.split('_')[1])/int(n.split('_')[2])) if n[:2]=='Li' else log(int(n[1:]))
    return sum(mpf(c.p)/c.q*mp.fprod(s[g]**p for g,p in m.as_powers_dict().items() if g!=1) for m,c in e.as_coefficients_dict().items())
def val0(k): return sum(mpf(R(v).p)/R(v).q*mp.fprod(polylog(2,mpf(R(a[1]).p)/R(a[1]).q) if isinstance(a,tuple) else pi**2/6 if a=='z2' else log(int(a[1:])) for a in kk) for kk,v in res[k].items())
for k in (-2,-1,0): print(k,mp.nstr(pi*val(out[k]),30),mp.nstr(abs(val(out[k])-val0(k)),3)); print(out[k])
pickle.dump(out,open('gsimple.pkl','wb'))

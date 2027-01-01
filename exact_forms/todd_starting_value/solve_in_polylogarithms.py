# solve_in_polylogarithms.py: solves the 23 integrals in polylogarithms, order by order in eps
# order-by-order solution, class by class; elements: {(const monomial tuple, word tuple): rational function of y}
import sympy as sp, pickle, sys
from functools import lru_cache
from mpmath import mp, mpf, pslq, pi, log, polylog, zeta, nstr, linspace
from block_system import *
from solve_blocks import ts
mp.dps=110; R=sp.Rational; KMAX=int(sys.argv[1]) if len(sys.argv)>1 else 1
order,U,CC=pickle.load(open('C.pkl','rb')); n=len(order); ix={m:i for i,m in enumerate(order)}
nd=pickle.load(open('ims.pkl','rb')); nodes=list(nd)
LET={'0':1/y,'3':1/(y-3),'3/2':1/(y-R(3,2)),'7/2':1/(y-R(7,2)),'-1/2':1/(y+R(1,2)),'-21/2':1/(y+R(21,2)),'q1':(4*y-1)/(2*y**2-y+3),'q2':(4*y-15)/(2*y**2-15*y+24)}
LV={'0':0,'3':3,'3/2':R(3,2),'7/2':R(7,2),'-1/2':-R(1,2),'-21/2':-R(21,2)}
Q={'q1':2*y**2-y+3,'q2':2*y**2-15*y+24}
# numerics of words with last letter != 0: Taylor series in y
NT=720
@lru_cache(None)
def wser(w,Ys):
    Y=mpf(Ys)
    # returns list of terms t_n = coefficient_n*Y^n of G(w;Y), n>=1 (n=0 for the empty word)
    if not w: return [mpf(1)]+[mpf(0)]*NT
    inner=wser(w[1:],Ys); a=w[0]
    if a in LV:
        av=LV[a]
        if av==0:
            assert abs(inner[0])==0; return [mpf(0)]+[inner[k]/k for k in range(1,NT+1)]
        x=Y/(mpf(av.p)/av.q if hasattr(av,'p') else mpf(av)); s=mpf(0); out=[mpf(0)]   # 1/(y-a) = -1/a Sum (y/a)^k
        for k in range(1,NT+1): s=s*x+inner[k-1]*x if False else (s*x+inner[k-1]*x); out.append(-s/k)
        return out
    c0,c1,c2,n0,n1={'q1':(3,-1,2,-1,4),'q2':(24,-15,2,-15,4)}[a]   # (n0+n1 y)/(c0+c1 y+c2 y^2)
    p=[]; 
    for k in range(NT+1):
        v=(n0 if k==0 else n1*Y if k==1 else mpf(0))-(c1*Y*p[k-1] if k>=1 else 0)-(c2*Y*Y*p[k-2] if k>=2 else 0); p.append(mpf(v)/c0)
    out=[mpf(0)]
    for k in range(1,NT+1): out.append(Y*sum(p[j]*inner[k-1-j] for j in range(k))/k)
    return out
YS={k:mp.nstr(nd[k][0],100) for k in nodes}
def wnum(w,k): return sum(wser(w,YS[k]))
CONS={}   # constant symbols -> value; monomials are sorted tuples
CONS.update(l2=log(mpf(2)),l3=log(mpf(3)),l7=log(mpf(7)),z2=zeta(2),z3=zeta(3),Lm=polylog(2,-mpf(1)/7))
def cnum(c):
    r=mpf(1)
    for x in c: r*=CONS[x]
    return r
ylam=sp.lambdify(y,y)
def fnum(f,k): 
    Y=nd[k][0]; s=mpf(0)
    for (c,w),r in f.items():
        nu,de=sp.fraction(sp.together(r)); s+=cnum(c)*wnum(w,k)*mp.polyval([mpf(x.p)/x.q for x in sp.Poly(nu,y).all_coeffs()],Y)/mp.polyval([mpf(x.p)/x.q for x in sp.Poly(de,y).all_coeffs()],Y)
    return s
def add(f,key,r):
    v=sp.together(f.get(key,0)+r); v=sp.cancel(v)
    if v==0: f.pop(key,None)
    else: f[key]=v
def integ(f):   # primitive, sum of words without constant; returns (F, residue at 0 of the pure rational part per constant)
    F={}; log0={}; work=dict(f)
    while work:
        key=max(work,key=lambda kk:(len(kk[1]),kk)); r=work.pop(key); c,w=key
        r=sp.apart(sp.cancel(sp.together(r)),y); prim=sp.Integer(0)
        for tm in sp.Add.make_args(sp.expand(r) if r.is_polynomial(y) else r):
            if tm==0: continue
            nu,de=sp.fraction(sp.factor(tm))
            if not de.has(y): prim+=sp.integrate(tm,y); continue
            fl=[(g,m) for g,m in sp.factor_list(de)[1] if g.has(y)]; assert len(fl)==1,(tm,); g,m=fl[0]
            if sp.degree(g,y)==1:
                a=sp.solve(g,y)[0]; co=sp.cancel(tm*(y-a)**m); assert not co.has(y),tm
                if m>1: prim+=-co/((m-1)*(y-a)**(m-1)); continue
                l=str(a)
                if a==0 and not w: log0[c]=log0.get(c,0)+co; continue
                add(F,(c,(l,)+w),co)
            else:
                nm=[k for k,v in Q.items() if sp.simplify(v/g).is_number][0]; co=sp.cancel(tm/LET[nm]); assert m==1 and not co.has(y),('quadratic',tm)
                add(F,(c,(nm,)+w),co)
        if prim!=0:
            add(F,(c,w),prim)
            if w: 
                kk=(c,w[1:]); v=sp.cancel(sp.together(work.get(kk,0)-prim*LET[w[0]]))
                if v==0: work.pop(kk,None)
                else: work[kk]=v
    return F,{c:v for c,v in log0.items() if sp.simplify(v)!=0}
MON={0:[()],1:[('l2',),('l3',),('l7',)]}
MON[2]=[tuple(sorted(a+b)) for i,a in enumerate(MON[1]) for b in MON[1][i:]]+[('z2',),('Lm',)]
MON[3]=sorted(set(tuple(sorted(a+b)) for a in MON[1] for b in MON[2]))+[('z3',)]
def fitc(v,tag,wmax=3):
    if abs(v)<mpf(10)**-60: return {}
    for W in range(0,wmax+1):
        bas=[m for w in range(W+1) for m in MON[w]]
        mp.dps=62 if W<2 else 80
        r=pslq([v]+[cnum(m) for m in bas],maxcoeff=10**(9 if W<2 else 6),maxsteps=10**6) if len(bas)<14 else None; mp.dps=110
        if r and r[0]!=0:
            chk=abs(v+sum(mpf(q)*cnum(m) for q,m in zip(r[1:],bas))/r[0])
            if chk<mpf(10)**(-58 if W<2 else -76): return {m:-R(q,r[0]) for q,m in zip(r[1:],bas) if q}
    nm='c%d'%len(CONS); CONS[nm]=v; print('   no fit, new constant',nm,tag,nstr(v,30)); return {(nm,):sp.Integer(1)}
def target(i,lam,k,node):   # numerical N_i^(k)/pi of class lam: Ui * Im class part  (class parts of masters)
    Y,o,ex=nd[node]; m=order[i]
    from basis_change import Ui
    s=mpf(0); ok=True
    for j in range(n):
        u=Ui[i,j]
        if u==0: continue
        if ex[order[j]]<k: ok=False
        nu,de=sp.fraction(sp.together(u)); s+=sp.lambdify(y,nu,'mpmath')(Y)/mpf(sp.lambdify(y,de,'mpmath')(Y))*o[order[j]].get((lam,0),{}).get(k,mpf(0))
    return s/pi,ok
if __name__=='__main__':
    # topological order for the eps^0 couplings
    dep={i:{j for j in range(n) if (i,j) in CC and any(k<=0 for k in CC[(i,j)]) and j!=i} for i in range(n)}; topo=[]; 
    while len(topo)<n:
        nx=[i for i in range(n) if i not in topo and dep[i]<=set(topo)]; assert nx; topo+=nx
    N={}; KMIN=-2
    for lam in (-3,-1):
        # masters 0,1 needed one order higher because of 1/eps in the matrix
        for k,i in [(k,i) for i in (0,1) for k in range(KMIN,KMAX+3)]+[(k,i) for k in range(KMIN,KMAX+1) for i in topo if i>1]:
            if True:
                f={}
                for j in range(n):
                    if (i,j) not in CC and i!=j: continue
                    for l,c in CC.get((i,j),{}).items():
                        for key,r in N.get((lam,j,k-l),{}).items(): add(f,key,c*r)
                for key,r in N.get((lam,i,k-1),{}).items(): add(f,key,-lam*r/y)
                F,l0=integ(f)
                tv,ok=target(i,lam,k,nodes[0]); 
                if l0: print('LOG at',lam,i,k,l0)
                if not ok: print('order not exact',lam,i,k); continue
                c=tv-fnum(F,nodes[0])
                for m,q in fitc(c,(lam,i,k)).items(): add(F,(m,()),q)
                bad=max(abs(target(i,lam,k,z)[0]-fnum(F,z)) for z in nodes[1:]) if True else 0
                if bad>mpf(10)**-45: print('MISMATCH',lam,i,k,nstr(bad,5))
                if F: N[(lam,i,k)]=F
        print('class',lam,'done; elements',sum(len(v) for (a,b,c),v in N.items() if a==lam),flush=True)
    pickle.dump((N,CONS),open('N.pkl','wb'))

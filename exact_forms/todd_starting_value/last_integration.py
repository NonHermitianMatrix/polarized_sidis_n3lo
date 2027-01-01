# last_integration.py: the last integration, and its constants from the allowed powers of s23
import sys; sys.argv=['x']
from solve_in_polylogarithms import *
from basis_change import Um
import pickle
N,C=pickle.load(open('N.pkl','rb')); CONS.update(C)
SUB={}
def subc(f):
    g={}
    for (c,w),r in f.items():
        if len(c)==1 and c[0] in SUB:
            for m,q in SUB[c[0]].items(): add(g,(m,w),q*r)
        else:
            assert not any(x in SUB for x in c); add(g,(c,w),r)
    return g
N={k:subc(v) for k,v in N.items()}
KT=0
def master(lam,m,k):    # class part of A(m)/pi at order k
    f={}
    for j in range(n):
        u=Um[ix[m],j]
        if u==0: continue
        for key,r in N.get((lam,j,k),{}).items(): add(f,key,u*r)
    return f
def shuf(a,b):
    if not a: return {b:1}
    if not b: return {a:1}
    o={}
    for w,c in shuf(a[1:],b).items(): o[(a[0],)+w]=o.get((a[0],)+w,0)+c
    for w,c in shuf(a,b[1:]).items(): o[(b[0],)+w]=o.get((b[0],)+w,0)+c
    return o
def mulf(f,g):
    o={}
    for (c1,w1),r1 in f.items():
        for (c2,w2),r2 in g.items():
            for w,m in shuf(w1,w2).items(): add(o,(tuple(sorted(c1+c2)),w),r1*r2*m)
    return o
def addf(f,g,s=1):
    for k,r in g.items(): add(f,k,s*r)
    return f
# product of the two boxes: X = Ma Mb / M0, class -1, orders up to 0;  A = pi*(..) each, hence X/pi = a b/c with the pi-free parts
mA,mB,m0=(1,1,1,1,1,0,0,1,0),(0,1,0,1,1,1,1,1,0),(0,1,0,1,1,0,0,1,0)
c0=[master(-1,m0,k) for k in range(0,3)]; inv=[]
for k in range(3):
    if k==0: assert list(c0[0])==[((),())]; inv.append({((),()):1/c0[0][((),())]})
    else:
        f={}
        for j in range(1,k+1): addf(f,mulf(c0[j],inv[k-j]),-1)
        inv.append(mulf(f,inv[0]))
def prod(k):
    f={}
    for a in range(-2,k+3):
        for b in range(-2,k+3):
            c=k-a-b
            if 0<=c<3: addf(f,mulf(mulf(master(-1,mA,a),master(-1,mB,b)),inv[c]))
    return f
RT={m:ts(sp.factor(P(v).subs(d,4-2*e)),0,3) for m,v in rt.items() if m in use}
htt=sp.factor(P(rt[T]).subs(d,4-2*e)); h0=1/(y*(3-y)*(y-R(3,2))*(R(7,2)-y)); CT={k:v for k,v in ts(sp.together(htt-sp.diff(h0,y)/h0),0,2).items() if v!=0}
print('homogeneous term of the top integral per order',{k:sp.apart(v,y) for k,v in CT.items()}, 'lowest order of the row',min(min(v) for v in RT.values()))
Pk={k:prod(k) for k in range(-2,KT+1)}; print('product of boxes: orders',{k:len(v) for k,v in Pk.items()})
bb=(1,1,1,1,1,1,1,1,0)
NT={}
def source(lam,k):
    f={}
    for m,cs in RT.items():
        for l,c in cs.items():
            if m==bb: g=Pk.get(k-l,{}) if lam==-1 else {}
            else:
                g=master(lam,m,k-l); ct=cat(m)
                if ct!=1: g={kk:ct*r for kk,r in g.items()}
            for key,r in g.items(): add(f,key,c*r/h0)
    return f
if __name__=='__main__':
    for lam in (-3,-1):
        pend=None
        for k in range(-3,KT+(2 if lam==-3 else 1)):
            f=source(lam,k)
            for l,c in CT.items():
                for key,r in NT.get((lam,k-l),{}).items(): add(f,key,c*r)
            for key,r in NT.get((lam,k-1),{}).items(): add(f,key,-lam*r/y)
            F,l0=integ(f)
            if l0:   # constant of the previous order: (−1−lam) eps/y * c must cancel the residue
                print('class',lam,'order',k,'residue at 0:',l0); fac=-1-lam
                cc={c:-v/fac for c,v in l0.items()}
                for c,v in cc.items(): add(NT.setdefault((lam,k-1),{}),(c,()),v)
                f=source(lam,k)
                for l,c in CT.items():
                    for key,r in NT.get((lam,k-l),{}).items(): add(f,key,c*r)
                for key,r in NT.get((lam,k-1),{}).items(): add(f,key,-lam*r/y)
                F,l0=integ(f); assert not l0
            if lam==-1:
                from constant_term_at_zero import laurent
                L0=laurent(F); print('class -1 order',k,'terms at y->0:',L0)
                for (o,c),v in L0.items():
                    assert o==0; add(F,(c,()),-v)
            NT[(lam,k)]=F
    for k,v in NT.items(): print(k,len(v),sorted(set(w for _,w in v)))
    pickle.dump((NT,{k:v for k,v in CONS.items() if k not in SUB}),open('NT.pkl','wb'))

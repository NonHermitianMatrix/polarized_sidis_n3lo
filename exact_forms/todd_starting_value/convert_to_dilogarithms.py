# convert_to_dilogarithms.py: rewrites the starting value in logarithms and dilogarithms
# g(3,-1/2,1/3) in log of primes and Li2 of rational arguments: exact conversion of the words, no fit
import sys; sys.argv=['x']
from solve_in_polylogarithms import *
import starting_value_in_words as fin
from starting_value_in_words import gval
from sympy import factorint
NT,CO=pickle.load(open('NT.pkl','rb')); Y=R(1,3)
E={}   # element: {tuple of atoms (sorted): rational}; atoms 'L<p>', 'z2', ('Li',arg)
def ad(E,k,v):
    E[k]=E.get(k,0)+v
    if E[k]==0: del E[k]
def lin(q):   # log of a positive rational
    q=R(q); assert q>0,q; o={}
    for p,m in factorint(q.p).items(): 
        if p!=1: o[('L%d'%p,)]=R(m)
    for p,m in factorint(q.q).items():
        if p!=1: o[('L%d'%p,)]=o.get(('L%d'%p,),0)-m
    return o
def mul(a,b):
    o={}
    for x,p in a.items():
        for z,q in b.items(): ad(o,tuple(sorted(x+z,key=str)),p*q)
    return o
def comb(*ts_):
    o={}
    for c,f in ts_:
        for k,v in f.items(): ad(o,k,c*v)
    return o
def Li(x):  # real part conventions: reduce to |arg|<=1, Li2(x) for x<1 only
    x=R(x); assert x<1
    if x<-1: return comb((-1,Li(1/x)),(-1,{('z2',):R(1)}),(-R(1,2),mul(lin(-x),lin(-x))))
    return {(('Li',x),):R(1)} if x!=0 else {}
LR={k:R(v) if not isinstance(v,int) else R(v) for k,v in LV.items()}
def w1(a): return lin(1-Y/LR[a]) if a in LR else lin((Q[a].subs(y,Y))/(Q[a].subs(y,0)))
# G(a,b;Y), a,b rational non-zero letters outside [0,Y]:  Int_0^Y log(1-x/b)/(x-a) dx
def w2r(a,b):
    if a=='0': return comb((-1,Li(Y/LR[b])))
    if a==b: return comb((R(1,2),mul(w1(a),w1(a))))
    A,Bb=LR[a],LR[b]
    # antiderivative: log(1-x/b) log((x-a)/(b-a)) + Li2((b-x)/(b-a)), for (x-a)/(b-a)>0; otherwise through the shuffle/other branch
    def F(x):
        u=(x-A)/(Bb-A)
        if u>0: 
            v=(Bb-x)/(Bb-A)   # <1
            return comb((1,mul(lin(1-x/Bb),lin(u)) if x!=0 else {}),(1,Li(v)))
        return None
    if F(Y) is None:   # a between... use G(a,b)=G(a)G(b)-G(b,a)
        return comb((1,mul(w1(a),w1(b))),(-1,w2r(b,a)))
    return comb((1,F(Y)),(-1,F(R(0))))
def num(E):
    s=mpf(0)
    for k,v in E.items():
        v=R(v); r=mpf(v.p)/v.q
        for a in k:
            if a=='z2': r*=zeta(2)
            elif isinstance(a,tuple): r*=polylog(2,mpf(a[1].p)/a[1].q)
            else: r*=log(mpf(int(a[1:])))
        s+=r
    return s
fin.gval  # sets the point 'A'
if __name__=='__main__':
    bad=0
    for a in LR:
        for b in LR:
            if b=='0': continue
            dv=abs(num(w2r(a,b))-wnum((a,b),'A')); bad=max(bad,dv)
    print('two-letter words, largest difference',nstr(bad,3))
    # quadratic letters: d Li2(f) = -log(1-f) dlog f ; relations 1-f ~ q
    # f3=y(7/2-y)/(3(y+1/2)), 1-f3 = q1/(6(y+1/2));  f2=(y-3)(y-7/2)/(y-3/2), 1-f2 = -q2/(2(y-3/2)); f4=y(7/2-y)/(4(3-y)), 1-f4=q2/(8(3-y))
    tot={}
    for lam in (-3,-1):
        for k in (-2,-1,0):
            pass
    # g_k: combine the factor [y(3-y)]^eps y^(lam eps)
    res={-2:{},-1:{},0:{}}
    CM={'l2':'L2','l3':'L3','l7':'L7','z2':'z2'}
    for lam in (-3,-1):
        a=comb((1,lin(Y*(3-Y))),(lam,lin(Y)))
        for k in (-2,-1,0):
            f=NT.get((lam,k),{}); q2w={}; val={}
            for (c,w),r in f.items():
                r=sp.sympify(r).subs(y,Y)
                if r==0: continue
                cst={tuple(sorted([CM[x] for x in c])):R(1)} if 'Lm' not in c else {(('Li',R(-1,7)),):R(1)}
                if len(w)==2 and (w[0][0]=='q' or w[1][0]=='q'):
                    assert not c; q2w[w]=q2w.get(w,0)+r; continue
                W={():R(1)} if not w else w1(w[0]) if len(w)==1 else w2r(*w)
                for kk,v in mul(cst,W).items(): ad(val,kk,r*v)
            res.setdefault('q',{}); 
            for w,r in q2w.items(): res['q'][w]=res['q'].get(w,0)+r
            p=a0={():R(1)}
            for j in range(0,1-k):
                if k+j<=0:
                    for kk,v in mul(val,p).items(): ad(res[k+j],kk,v)
                p=comb((R(1,j+1),mul(p,a)))
    q=res.pop('q'); print('words with quadratic letters',q)
    for Qn in ('q1','q2'):
        single={}
        for (u,v),r in q.items():
            if Qn not in (u,v): continue
            if u==v: 
                for kk,x in mul(w1(Qn),w1(Qn)).items(): ad(res[0],kk,r*x/2)
            elif u==Qn:   # G(q,b) = G(q)G(b) - G(b,q)
                for kk,x in mul(w1(Qn),w1(v)).items(): ad(res[0],kk,r*x)
                single[v]=single.get(v,0)-r
            else: single[u]=single.get(u,0)+r
        single={k:v for k,v in single.items() if v!=0}; print(Qn,'words (a,q):',single)
        # Li2(f)(Y)-Li2(f)(0) = -Int log(1-f) dlog f, log(1-f) = log(q(x)/q(0)) + const - log(1-x/b)  (b: the letter in the denominator of 1-f)
        if Qn=='q1': rel=[(R(19,45),R(0),{'0':1,'7/2':1,'-1/2':-1},'-1/2',sp.Integer(1))]
        else: rel=[(R(-152,21),R(-7),{'3':1,'7/2':1,'3/2':-1},'3/2',R(8)),(R(19,192),R(0),{'0':1,'7/2':1,'3':-1},'3',sp.Integer(1))]
        for fY,f0,ds,b,c0 in rel:
            assert 1-f0==c0
            # Sum_a ds[a] G(a,q) = -Li2(f(Y))+Li2(f(0)) - log(c0) Sum ds[a] G(a) + Sum ds[a] G(a,b)
            piv={'q1':'7/2','q2':'3/2'}[Qn] if len(rel)==1 or b=='3/2' else '0'
            co=R(single[piv])/ds[piv]
            for a_,d_ in ds.items(): single[a_]=single.get(a_,0)-co*d_
            e=comb((-1,Li(fY)),(1,Li(f0)))
            if c0!=1: e=comb((1,e),*[(-d_,mul(lin(c0),w1(a_))) for a_,d_ in ds.items()])
            e=comb((1,e),*[(d_,w2r(a_,b)) for a_,d_ in ds.items()])
            if __debug__:
                chk=num(e)-sum(d_*wnum((a_,Qn),'A') for a_,d_ in ds.items()); print('  relation check',nstr(chk,3))
            for kk,x in e.items(): ad(res[0],kk,co*x)
        assert all(v==0 for v in single.values()),single
    for k in (-2,-1,0): print(k,'terms',len(res[k]),'difference to the stored number',nstr(num(res[k])*pi-fin.gb[k],4))
    pickle.dump(res,open('gexact.pkl','wb'))
    for k in (-2,-1,0): print(k,{'*'.join(('Li2(%s)'%a[1]) if isinstance(a,tuple) else a for a in kk):str(v) for kk,v in sorted(res[k].items(),key=str)})

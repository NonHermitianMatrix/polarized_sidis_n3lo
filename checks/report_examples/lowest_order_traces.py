# lowest_order_traces.py: Dirac traces of the lowest order in D dimensions, independent of all other programs
# lowest_order_traces.py: Dirac traces in D dimensions for gamma* q -> q g*(s23), gamma* q -> g q, gamma* g -> q qbar.  Independent of all project code.
import sympy as sp, pickle
from functools import lru_cache
D,s,t,y,Q2=sp.symbols('D s t y Q2')
# momenta: p, q, k (= k1), K = p+q-k
base={('p','p'):0,('k','k'):0,('q','q'):-Q2,('p','q'):(s+Q2)/2,('k','q'):-(t+Q2)/2,('k','p'):(Q2+s-y+t)/2}
def dot(a,b):
    r=0
    for x,cx in a:
        for z,cz in b: r+=cx*cz*base[tuple(sorted((x,z)))]
    return sp.expand(r)
V=lambda **c: tuple(sorted(c.items()))
# a string is a tuple of ('v',vec) or ('i',name)
@lru_cache(None)
def tr(S):
    S=list(S)
    if len(S)==0: return sp.Integer(4)
    if len(S)%2: return sp.Integer(0)
    # contract repeated indices first (closest pair)
    pos={}; best=None
    for n,x in enumerate(S):
        if x[0]=='i':
            if x[1] in pos:
                d=n-pos[x[1]]
                if best is None or d<best[1]-best[0]: best=(pos[x[1]],n)
            pos[x[1]]=n
    if best:
        i,j=best
        if j==i+1: return sp.expand(D*tr(tuple(S[:i]+S[j+1:])))
        a=S[i+1]; idx=S[i]     # g^m a = 2 a^m - a g^m
        t1=S[:i]+S[i+2:j]+[a]+S[j+1:]          # partner gamma_m replaced by a
        t2=S[:i]+[a,idx]+S[i+2:]
        return sp.expand(2*tr(tuple(t1))-tr(tuple(t2)))
    r=0
    for n in range(1,len(S)):
        r+=(-1)**(n+1)*dot(S[0][1],S[n][1])*tr(tuple(S[1:n]+S[n+1:]))
    return sp.expand(r)
def v(**c): return ('v',V(**c))
I=lambda n:('i',n)
def tensor(proj,chan):
    # amplitude strings: list of (coef,[...]) with photon index m and gluon index r
    # quark(p) -> quark(k): kbar [ g^r (p+q) g^m /s + g^m (k-q) g^r /t ] p
    if chan=='qq': kf,ki=v(k=1),v(p=1); A=[(1/s,['r',v(p=1,q=1),'m']),(1/t,['m',v(k=1,q=-1),'r'])]
    if chan=='qg': # detected gluon k, unobserved quark K = p+q-k (y=0): K-q = p-k
        u=-Q2-s-t+y; kf,ki=v(p=1,q=1,k=-1),v(p=1); A=[(1/s,['r',v(p=1,q=1),'m']),(1/u,['m',v(p=1,k=-1),'r'])]
    if chan=='gq': # gluon p in, quark k, antiquark K: kbar[ g^m (k-q) g^r/t + g^r (k-p) g^m/u ] K
        u=-Q2-s-t+y; kf,ki=v(k=1),v(p=1,q=1,k=-1); A=[(1/t,['m',v(k=1,q=-1),'r']),(1/u,['r',v(k=1,p=-1),'m'])]
    tot=0
    for c1,a in A:
        for c2,b in A:
            br=list(reversed(b))
            conv=lambda L: [ (I('r') if x=='r' else (I('m') if proj=='G' else v(p=1)) if x=='m' else x) for x in L]
            tot+=c1*c2*tr(tuple([kf]+conv(a)+[ki]+conv(br)))
    return sp.factor(sp.together(-tot))        # -g for the gluon polarization sum
R={}
for ch in ('qq','qg','gq'):
    for pr in ('G','PP'):
        R[ch,pr]=tensor(pr,ch); 
        print(ch,pr,'=',sp.factor(R[ch,pr].subs(y,0)) if ch!='qq' else R[ch,pr])
pickle.dump(R,open('tree.pkl','wb'))

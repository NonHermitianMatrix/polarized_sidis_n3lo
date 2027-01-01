# line_weights_start.py: first step: basis functions and Gauss rule
import sys; sys.path.insert(0,'.')
from mpmath import mp, mpf, log, quad, matrix, lu_solve
import mpmath as m
mp.dps=40
def gl(N):
    xs=[];
    import numpy as np
    x0,_=np.polynomial.legendre.leggauss(N)
    for x in x0:
        x=m.findroot(lambda t:m.legendre(N,t),mpf(float(x))); d=N*(m.legendre(N-1,x)-x*m.legendre(N,x))/(1-x*x); xs.append(((1+x)/2,1/((1-x*x)*d*d)))
    return xs
maps={'p1':(lambda u:u*u*(3-2*u),lambda u:6*u*(1-u)),'p2':(lambda u:u**3*(10-15*u+6*u*u),lambda u:30*u*u*(1-u)**2)}
half=mpf(1)/2
def exact(f): return quad(lambda q:f(q,1-q),[0,half])+quad(lambda q:f(1-q,q),[0,half])
L=log
tests={'L4':lambda y,v:L(y)**4,'R4':lambda y,v:L(v)**4,'L3/(1+3y)':lambda y,v:L(y)**3/(1+3*y),'yL4':lambda y,v:y*L(y)**4,'R3 y/(2-y)':lambda y,v:L(v)**3*y/(2-y),'LR':lambda y,v:L(y)**2*L(v)**2/(1+y),'pole.3':lambda y,v:L(v)**2/(y+mpf('.3'))**2}
ex={k:exact(f) for k,f in tests.items()}
def basis(N):
    b=[lambda y,v,k=k:L(y)**k for k in range(5)]+[lambda y,v,k=k:L(v)**k for k in range(1,5)]
    ext=[lambda y,v:y,lambda y,v:y*L(y),lambda y,v:v*L(v),lambda y,v:y*L(y)**2,lambda y,v:v*L(v)**2,lambda y,v:y*y,lambda y,v:y*L(y)**3,lambda y,v:v*L(v)**3,lambda y,v:y**3,lambda y,v:y*y*L(y),lambda y,v:v*v*L(v)]
    return (b+ext)[:N]
for N in (12,14,16,20):
    for nm,(g,dg) in maps.items():
        P=gl(N); y=[(g(u),g(1-u)) for u,w in P]; w=[w*dg(u) for u,w in P]
        B=basis(N); A=matrix(N,N); r=matrix(N,1)
        for i,b in enumerate(B):
            r[i]=exact(b)
            for j in range(N): A[i,j]=b(*y[j])
        w2=lu_solve(A,r)
        print(N,nm,'min y/ymax',m.nstr(min(q[0] for q in y),3),'sum|w2|',m.nstr(sum(abs(q) for q in w2),3))
        for k,f in tests.items():
            print('   %-12s mapped GL %-9s refitted %s'%(k,m.nstr(sum(a*f(*b) for a,b in zip(w,y))/ex[k]-1,2),m.nstr(sum(a*f(*b) for a,b in zip(w2,y))/ex[k]-1,2)))

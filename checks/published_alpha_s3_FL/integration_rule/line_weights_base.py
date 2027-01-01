# line_weights_base.py: second step: points and weights, 17 points
exec(open('line_weights_start.py').read().split("for N in (12")[0])
from fractions import Fraction as Fr
from sympy import isprime
import json
Y=Fr(2501,4050); P0=Fr(3,10)
ext=[(lambda y,v,a=a,b=b,c=c,d=d:y**a*v**b*L(y)**c*L(v)**d) for a,b,c,d in ((1,0,0,0),(1,0,1,0),(0,1,0,1),(1,0,2,0),(0,1,0,2),(1,0,3,0),(0,1,0,3),(2,0,0,0))]
B0=basis(9)+ext
tests['yL4']=lambda y,v:y*L(y)**4/(1+y); tests['L4 mix']=lambda y,v:(L(y)**4-3*L(y)**3+L(v)**2*L(y))/(1+2*y); tests['R4 mix']=lambda y,v:(L(v)**4+5*L(v)**2)/(3-y)
ex={k:exact(f) for k,f in tests.items()}
def near(u,right):
    d=(1-u if right else u)*float(Y); best=None
    q=7
    while True:
        q+=1
        if not isprime(q): continue
        p=round((float(Y)-d if right else d)*q)
        if p<=0: continue
        e=(float(Y)-p/q) if right else p/q
        if abs(e/d-1)<(.03 if d>.02 else .1): return Fr(p,q)
low=[2**-13,2**-11,2**-9,2**-7,2**-5,1/14,1/6,1/3]
ys=[near(u,0) for u in low]+[P0]+[near(1-u,1) for u in low][::-1]
ys=sorted(ys); us=[y/Y for y in ys]; N=len(ys)
Q=[(mpf(q.numerator)/q.denominator,mpf((1-q).numerator)/(1-q).denominator) for q in us]
A=matrix(N,N); b=matrix(N,1)
for i in range(N):
    b[i]=exact(B0[i])
    for j in range(N): A[i,j]=B0[i](*Q[j])
w=lu_solve(A,b)
print('sum|w|',m.nstr(sum(abs(q) for q in w),4)); 
for k,f in tests.items(): print(k,m.nstr(sum(a*f(*q) for a,q in zip(w,Q))/ex[k]-1,2))
for y,u in zip(ys,us): print(y, y-Fr(41,50), float(u), float(1-u))
json.dump([[str(y),str(y-Fr(41,50))] for y in ys],open('line_nodes.json','w'))
json.dump({'y':[str(y) for y in ys],'w':[m.nstr(w[i],25) for i in range(N)]},open('line_weights_17_points.json','w'))

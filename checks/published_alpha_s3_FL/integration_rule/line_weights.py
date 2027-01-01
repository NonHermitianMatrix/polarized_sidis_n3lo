# line_weights.py: third step: points and weights, 21 points
src=open('line_weights_base.py').read(); a=src.index('ys=[near(u,0)'); exec(src[:a])
add=[near(1-u,1) for u in (.24,.108,.049,.0175)]
ys=sorted([near(u,0) for u in low]+[P0]+[near(1-u,1) for u in low]+add); us=[y/Y for y in ys]; N=len(ys); print('extra',[(str(y),str(y-Fr(41,50)),float(1-y/Y)) for y in add],N)
Q=[(mpf(q.numerator)/q.denominator,mpf((1-q).numerator)/(1-q).denominator) for q in us]
base=basis(9)
def P(a,b,c,d): return lambda y,v:y**a*v**b*L(y)**c*L(v)**d
# end-point functions; near the upper end the integrand varies on the scale v0 (pole of the hats close to the end): poles in v + v0
vt=mpf(41)/50/(mpf(2501)/4050)-1
def T(k): return lambda y,v:(vt/(v+vt))**k
sets={'tp17':[P(1,0,1,0),P(0,1,0,1)]+[T(k) for k in range(1,7)],
 'tp21':[P(1,0,0,0),P(1,0,1,0),P(0,1,0,1),P(1,0,2,0),P(0,1,0,2),P(2,0,0,0)]+[T(k) for k in range(1,7)],
 'tq21':[P(1,0,1,0),P(0,1,0,1),P(1,0,2,0),P(0,1,0,2)]+[T(k) for k in range(1,9)]}
out={'y':[str(y) for y in ys],'w':{}}
allys,allQ=ys,Q; out={'w':{},'y':{}}
for nm,e in sets.items():
    keep=[k for k,yy in enumerate(allys) if nm!='tp17' or yy not in add]; Q=[allQ[k] for k in keep]; N=len(Q); out['y'][nm]=[str(allys[k]) for k in keep]
    B0=base+e; A=matrix(N,N); b=matrix(N,1)
    for i in range(N):
        b[i]=exact(B0[i])
        for j in range(N): A[i,j]=B0[i](*Q[j])
    w=lu_solve(A,b); out['w'][nm]=[m.nstr(q,25) for q in w]; print(nm,'sum|w|',m.nstr(sum(abs(q) for q in w),4),' '.join(k+' '+m.nstr(sum(a*f(*q) for a,q in zip(w,Q))/ex[k]-1,2) for k,f in tests.items()))
json.dump(out,open('line_weights.json','w'))

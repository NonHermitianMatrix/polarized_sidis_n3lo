# method_formulas.py: formulas of the method sections
# method_formulas.py: formulas of the sections on the NNLO formalism
import sympy as sp, re, sys, itertools
from mpmath import mp, mpf, quad, gamma, beta, hyp3f2, zeta, polylog, log, nstr, linspace
mp.dps=30
# 1. kinematic points: relations between propagators, and the invariants of the planar family
s,t,y,Q2=sp.symbols('s t y Q2')
G={('p','p'):0,('q','q'):-Q2,('k','k'):0,('p','q'):(s+Q2)/2,('k','q'):-(Q2+t)/2,('k','p'):(Q2+s+t-y)/2}
def dot(a,b): return sp.expand(sum(a[i]*b[j]*G[tuple(sorted((i,j)))] for i in a for j in b))
def v(**k): return k
def sub(a,b): return {i:a.get(i,0)-b.get(i,0) for i in set(a)|set(b)}
sq=lambda a: sp.simplify(dot(a,a))
A,B,C,Dp=v(p=0),v(p=1),v(p=1,q=1),v(p=1,q=1,k=-1)
print('AB2,BC2,CD2,DA2,AC2,BD2 =',[sq(sub(a,b)) for a,b in ((A,B),(B,C),(C,Dp),(Dp,A),(A,C),(B,Dp))])
P=Dp
print('collinear limits: (za P-p-q)^2, ((1-zc)..)  ->',
  [sp.factor((sq({'p':z-1,'q':z-1,'k':-z})).subs(y,0)) for z in [sp.Symbol('za')]],
  [sp.factor(sq(sub({'p':1,'q':1,'k':-1},{'p':1+z,'q':z,'k':-z})).subs(y,0)) for z in [sp.Symbol('zc')]],
  [sp.factor(sq(sub({'p':1,'q':1,'k':-1},{'p':1+z,'q':1+z,'k':-z})).subs(y,0)) for z in [sp.Symbol('zc')]])
# parallelogram relation d_{R+R'}-d_R-d_R'+d_0 = 2 R.R'
for a,b in ((v(p=1),v(q=1)),(v(q=1),v(k=-1)),(v(p=1),v(k=-1))): print('2R.R\' =',sp.factor(2*dot(a,b)),end='; ')
print()
# 2. the three-collinear constant
F=lambda e: hyp3f2(1,-e,-2*e,1-2*e,1-3*e,1)
e=mpf(-3)/10
I=quad(lambda u: quad(lambda w: u**(-e)*(1-u)**(-1-2*e)*w**(-e)*(1-w)**(-1-e)/(1-(1-u)*(1-w)),[0,.5,1]),[0,.5,1])
print('F integral/formula',nstr(I/(gamma(1-e)**2*gamma(-2*e)*gamma(-e)/gamma(1-3*e)/gamma(1-2*e)*F(e)),10))
for ee in (mpf('1e-3'),): print('F expansion remainder/eps^5',nstr((F(ee)-1-2*zeta(2)*ee**2-14*zeta(3)*ee**3-60*zeta(4)*ee**4)/ee**5,6))
# phase-space exponent
nc,ns,ep=sp.symbols('nc ns ep'); ex=sp.expand((nc-1)*(1-ep)+ns*(2-2*ep)-1)
print('phase space exponents',[ex.subs({nc:a,ns:b}) for a,b in ((3,0),(2,1),(1,2),(2,0),(1,1))])
# 3. words for the hard-loop constants: F'=eps(N1/(x-2)+N2/(x+1))F, random 2x2; integral of x^(al eps) F/(x-3)
mp.dps=20
N={2:mp.matrix([[1,2],[0,-1]]),-1:mp.matrix([[0,1],[3,1]])}; psi=mp.matrix([1,2]); al=mpf(2); S=mpf(3)
def Gp(w,x):
    if not w: return mpf(1)
    if all(a==0 for a in w): return log(x)**len(w)/mp.factorial(len(w))
    return quad(lambda z: Gp(w[1:],z)/(z-w[0]),[0,x])
def H(n):
    tot=mpf(0)
    for j in range(n+1):
        for w in itertools.product((2,-1),repeat=n-j):
            m=psi
            for a in reversed(w): m=N[a]*m
            tot+=(-al)**j*m[0]*Gp((0,)*j+(S,)+w,mpf(1))
    return tot
def direct(ep):   # solve the ODE by its power series at 0 (radius 1): two pieces
    from mpmath import odefun
    f=odefun(lambda x,Y: [ep*sum((N[a][i,0]*Y[0]+N[a][i,1]*Y[1])/(x-a) for a in N) for i in (0,1)],0,[psi[0],psi[1]])
    return quad(lambda x: x**(al*ep)*f(x)[0]/(x-S),[0,1])
h=mpf('0.002'); mp.dps=20
vals={k:direct(k*h) for k in (-1,0,1)}
print('order 0,1,2 words',[nstr(H(n),8) for n in (0,1,2)]); print('order 0,1,2 direct',nstr(vals[0],8),nstr((vals[1]-vals[-1])/2/h,6),nstr((vals[1]+vals[-1]-2*vals[0])/2/h**2,6))
# 4. delta(s23') along the convolution lines
xi,ze=sp.symbols('xi ze'); yi=t+xi*(y-t); yo=s-(s-y)/ze
x0=sp.solve(yi,xi)[0]; z0=sp.solve(yo,ze)[0]
print('xi0,zeta0,jac',sp.simplify(x0),sp.simplify(z0),sp.simplify(1/sp.diff(yi,xi)),sp.simplify((1/sp.diff(yo,ze)).subs(ze,z0)))

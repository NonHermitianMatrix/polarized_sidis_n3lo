# kinematics.py: kinematics, projections, convolution lines
# kinematics.py: kinematics, projectors, convolution lines, transition functions, cumulants
import sympy as sp
from sympy import Rational as Ra
s,t,y,Q,xi,ze=sp.symbols('s t y Q xi zeta',positive=True); eps=sp.symbols('eps')
g=sp.diag(1,-1,-1,-1); dot=lambda a,b:(a.T*g*b)[0]
P0=(Q**2+s)/(2*Q); p=sp.Matrix([P0,0,0,P0]); q=sp.Matrix([0,0,0,-Q])
E1=(Q**4+Q**2*s-2*Q**2*y+Q**2*t-s*t)/(2*Q*(Q**2+s)); kz=-(Q**2+t)/(2*Q); kT2=sp.simplify(E1**2-kz**2)
print('kT^2 =',sp.factor(kT2)); zh=(s+Q**2+t-y)/(s+Q**2)
print('kT^2 = -zh (st+Q^2 y)/(s+Q^2):',sp.simplify(kT2+zh*(s*t+Q**2*y)/(s+Q**2)))
k=sp.Matrix([E1,sp.sqrt(kT2),0,kz])
print('s,t,s23:',[sp.simplify(v) for v in (dot(p+q,p+q)-s, dot(q-k,q-k)-t, dot(p+q-k,p+q-k)-y)], 'pk/pq - zh', sp.simplify(dot(p,k)/dot(p,q)-zh))
# projectors: arbitrary conserved tensor in D dims
RL,RX,RY,D=sp.symbols('RL RX RY D'); a=2*Q/(Q**2+s); G=RL-RX-(D-3)*RY; Wpp=RL/a**2; xh=Q**2/(Q**2+s); e=(4-D)/2
F1=1/(1-e)*(-G/2+2*xh**2/Q**2*Wpp); F2=(3-2*e)/(1-e)*4*xh**3/Q**2*Wpp-xh/(1-e)*G
print('F1 proj D: ',sp.factor(sp.simplify(F1)),'| D=4:',sp.simplify(F1.subs(D,4)-(RX+RY)/2)); print('F2 proj D: ',sp.factor(sp.simplify(F2)),'| D=4:',sp.simplify(F2.subs(D,4)-xh*(2*RL+RX+RY)))
# convolution lines
pp=xi*p; print('in line :',[sp.factor(sp.simplify(dot(v,v))) for v in (pp+q,)],sp.simplify(dot(pp+q-k,pp+q-k)-(y-(1-xi)*(y-t))))
kk=k/ze; print('out line:',sp.simplify(dot(p+q-kk,p+q-kk)-(s-(s-y)/ze)),sp.simplify(dot(q-kk,q-kk)-(-Q**2+(Q**2+t)/ze)))
# transition function (commuting symbols suffice for one leg)
A,b0,b1,p0,p1,G1,G2=sp.symbols('a b0 b1 P0 P1 G1 G2'); Gm=1+A*G1+A**2*G2
da=-eps*A-b0*A**2; eq=sp.expand(sp.diff(Gm,A)*da-(A*p0+A**2*p1)*Gm)
sol=sp.solve([eq.coeff(A,1),eq.coeff(A,2)],[G1,G2],dict=True)[0]; print({k_:sp.expand(v) for k_,v in sol.items()})
# bare coupling: a0 = a mu^2eps Z, Z=1-b0 a/eps+a^2(b0^2/eps^2-b1/(2 eps)), from da0/dlnmu^2=0
Z=1-b0*A/eps+A**2*(b0**2/eps**2-b1/(2*eps)); da=-eps*A-b0*A**2-b1*A**3
print('coupling:',sp.series(sp.expand(eps*A*Z+sp.diff(A*Z,A)*da),A,0,4))
# vacuum polarisation factor
L=sp.symbols('L'); print('Pi:',sp.series(4*(1-eps)/(3-2*eps)*sp.gamma(1+eps)*sp.exp(sp.EulerGamma*eps)*sp.gamma(1-eps)**2/sp.gamma(2-2*eps)/eps*sp.exp(-eps*L),eps,0,1))

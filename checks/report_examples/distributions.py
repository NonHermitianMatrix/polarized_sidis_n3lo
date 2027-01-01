# distributions.py: distributions and the threshold logarithm
# distributions.py: distributions, cumulants, threshold logarithm of the gluon channels, Born colour factors
import sympy as sp, pickle, sys
from mpmath import *
mp.dps=30
# plus distribution identity with a test function, analytic continuation a<0
B=mpf('0.8'); a=mpf('-0.3'); phi=lambda x:cos(x)+x**2
lhs=quad(lambda x:x**(-1-a)*phi(x),[0,B/1000,B/10,B])
rhs=B**(-a)*(-phi(0)/a+sum((-a)**n/factorial(n)*quad(lambda x:log(x/B)**n/x*(phi(x)-phi(0)),[0,B/1000,B/10,B]) for n in range(0,40)))
print('plus',lhs/rhs)
# cumulant rule: A [1/(1-xi)]_+ + Bd delta(1-xi) on a cumulant, straight line s23' = s23 - r S
A,Bd,S,c=mpf('1.7'),mpf('0.6'),mpf('2.3'),mpf('0.01'); co=[mpf(2),mpf('-1.1'),mpf('0.4'),mpf('0.7')]
C=lambda x:sum(k*log(x/B)**m for m,k in enumerate(co)); l=log(c/B)
direct=A*(quad(lambda u:(C(c*(1-u))-C(c))/u,[0,0.5,1])-C(c)*log(S/c))+Bd*C(c)
J=lambda m:sum(binomial(m,j)*l**(m-j)*(-1)**j*factorial(j)*zeta(j+1) for j in range(1,m+1))
print('cumulant',direct/(A*sum(k*J(m) for m,k in enumerate(co))-(A*(log(S)-log(B)-l)-Bd)*C(c)))
# threshold slope of the as^2 hats against the Born functions of c1/c3
sys.path.insert(0,'../small_qT_limit')
src=open('../small_qT_limit/test_at_alpha_s2.py').read(); i=src.find("if __name__"); src=src if i<0 else src[:i]
ns={'__name__':'x'}; exec(compile(src,'x','exec'),ns); hat=ns['hat']
f=pickle.load(open('lo.pkl','rb')); s,t,y,Q2=sp.symbols('s t y Q2')
CF=mpf(4)/3; col={'qq':CF,'qg':CF,'gq':mpf(1)/2}
for ch in ('qq','qg','gq'):
    for (S0,T0) in ((3,sp.Rational(-1,2)),(sp.Rational(61,20),sp.Rational(-13,25))):
        o=[]
        for r in (1,2):
            fv=mpf(sp.N(f[ch,r].subs({s:S0,t:T0,y:0,Q2:1}),30)); y1,y2=mpf(10)**-14,mpf(10)**-15
            S1,T1=mpf(sp.N(S0,30)),mpf(sp.N(T0,30)); h=[z*hat(ch,S1,T1,z)['F%d'%r] for z in (y1,y2)]
            o.append(nstr((h[0]-h[1])/log(y1/y2)/(col[ch]/(2*pi**2)*fv)*pi,10))
        print(ch,S0,T0,'pi * L1 / Born =',o)

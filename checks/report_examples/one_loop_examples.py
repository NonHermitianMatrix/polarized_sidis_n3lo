# one_loop_examples.py: the one-loop examples, at finite eps
# one_loop_examples.py: the worked one-loop examples of the report, checked numerically at finite eps
from mpmath import *
mp.dps=30
e=mpf('-0.13'); D=4-2*e
G=gamma
# bubble: Disc from the closed form against the two-particle phase space
sy=mpf('0.37')
lhs=2j*sin(pi*e)*sy**(-e)*G(e)*G(1-e)**2/G(2-2*e)
Om=lambda n:2*pi**(n/2)/G(n/2)
PS=Om(D-1)/8*(sy/4)**(-e)
print('bubble  Disc / cut =',lhs/((-2j*pi)**2/(1j*pi**(D/2))*PS))
# triangle: cut = angular integral J ; class -1 constant and differential equation
X13,X23=mpf('-1'),mpf('-0.4')
A=lambda y:(X13+X23-y)/2
R=lambda y:sqrt(A(y)**2-X13*X23)
J=lambda y:quad(lambda c:(1-c*c)**(-e)/(A(y)+R(y)*c),[-1,0,1])
g=lambda y:R(y)*J(y)
I0=2**(1-2*e)*G(1-e)**2/G(2-2*e)
print('I0      ',I0/quad(lambda c:(1-c*c)**(-e),[-1,0,1]))
y0=mpf('0.21'); d=diff(g,y0)
print('ODE     ',d/(-e*A(y0)/R(y0)**2*g(y0)-(1-2*e)*I0/(2*R(y0))))
a,b=-X13,-X23
K=quad(lambda x:(x*(1-x))**(-e)/(a*x+b*(1-x)),[0,0.5,1])
print('J(0)    ',J(mpf(0))/(-2*4**(-e)*K))
lhs=-G(1+e)/e*2j*sin(pi*e)*K
rhs=(-2j*pi)**2/(1j*pi**(D/2))/8*4**e*Om(D-2)*J(mpf(0))
print('Disc tri',lhs/rhs)
# full triangle against its Disc at small y? closed eps=0 form of J
e0=quad(lambda c:1/(A(y0)+R(y0)*c),[-1,1]); print('eps=0 J ',e0/(log((A(y0)+R(y0))/(A(y0)-R(y0)))/R(y0)))
# solution to first order in eps through the Chen series
e=mpf('1e-6'); I0=2**(1-2*e)*G(1-e)**2/G(2-2*e)
def chen(y):
    b=(1-2*e)*I0; G0=g(mpf(0)); z=quad(lambda u:-1/(2*R(u)),[0,y])*b
    return G0+z+e*quad(lambda u:-A(u)/R(u)**2*(G0+b*quad(lambda w:-1/(2*R(w)),[0,u])),[0,y])
print('Chen O(e)',(chen(y0)-g(y0))/e)
# soft box: x1 integral etc. direct check of the region integral, eps<0 for x2, need -1<... use e=-0.13
e=mpf('-0.13'); W,T,Sg=mpf('0.7'),mpf('0.5'),mpf('1.3')
inner=quad(lambda u:quad(lambda v:(W*u*v+T*u+Sg*v)**(e-1),[0,1,10,1000,inf]),[0,1,10,1000,inf]) if False else None
f=lambda v:-(Sg*v)**e/(e*(W*v+T))
lhs=quad(f,[0,1,10,inf]); print('soft x4 ',lhs/(G(1+e)*G(1-e)/e**2*(Sg*T)**e*W**(-1-e)))
q=quad(lambda x:x**(2*e)*(x+1)**(-2-e),[0,1,inf]); print('soft x1 ',q/(G(1+2*e)*G(1-e)/G(2+e)))
# int_0^1 ln^j(1-u)/u
print('zeta    ',[nstr(quad(lambda u:log(1-u)**j/u,[0,0.5,1])/((-1)**j*factorial(j)*zeta(j+1)),12) for j in (1,2,3)])

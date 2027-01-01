# explicit_formulas.py: explicit lowest-order formulas and the explicit small-qT formula
# explicit_formulas.py: printed forms of the report: hand-derived Born terms, off-shell tensor, soft box, explicit small-q_T formula
import sympy as sp, pickle, sys, subprocess
R=pickle.load(open('tree.pkl','rb')); D,s,t,y,Q2=sp.symbols('D s t y Q2'); u=-Q2-s-t; v=-u
z=lambda e:sp.simplify(e)==0
print('qq G D-dim',z(R['qq','G'].subs(y,0)-2*(D-2)*((D-2)*(s**2+t**2)+2*(D-4)*s*t+4*Q2*v)/(s*t)),' PP',z(R['qq','PP'].subs(y,0)-2*(D-2)*v))
d4=lambda k:R[k].subs({D:4,y:0})
print('D=4: qq',z(d4(('qq','G'))-8*(s**2+t**2-2*Q2*u)/(s*t)),z(d4(('qq','PP'))+4*u),'qg',z(d4(('qg','G'))-8*(s**2+u**2-2*Q2*t)/(s*u)),z(d4(('qg','PP'))+4*t),'gq',z(d4(('gq','G'))+8*(t**2+u**2-2*Q2*s)/(t*u)),z(d4(('gq','PP'))-8*s))
Gy=8*(s*t*(s**2+t**2+2*Q2*v-2*(s+t+2*Q2)*y+2*y**2)+Q2*y*(s**2+t**2))/(s**2*t**2)
print('off-shell G',z(R['qq','G'].subs(D,4)-Gy),' PP',z(R['qq','PP'].subs(D,4)-4*(t-y)**2*(v-y)/t**2))
from mpmath import *
mp.dps=30
sys.path.insert(0,'../small_qT_limit'); import test_at_alpha_s2 as as2test
CF=mpf(4)/3; P=lambda a:2*CF*(1+a*a)/(1-a); a=1/(4*pi); S,T=mpf(61)/20,-mpf(13)/25; e2g=2/mpf(1)
for de in ('1e-2','1e-3','1e-5','1e-7'):
    de=mpf(de); Y=-S*T-de; x=1/(1+S); zz=(S+1+T-Y)/(S+1); q2=de/(zz*(S+1)); L=log(1/q2)
    F=2/zz*a**2/(pi*q2)*(-2*P(x)*P(zz)*L+P(x)*(2*P(zz)*log(zz)+2*CF*(1-zz))+2*CF*(1-x)*P(zz))
    h=as2test.hat('qq',S,T,Y); print('delta',nstr(de,3),'hat F1',nstr(h['F1'],10),'explicit',nstr(F,10),'ratio-1',nstr(h['F1']/F-1,4),'F2/(2xF1)-1',nstr(h['F2']/(2*x*h['F1'])-1,4),flush=True)

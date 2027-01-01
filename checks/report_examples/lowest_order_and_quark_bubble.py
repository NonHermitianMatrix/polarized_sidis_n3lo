# lowest_order_and_quark_bubble.py: lowest order and quark-bubble terms against the stored results
# lowest_order_and_quark_bubble.py: LO hats and the fermion-bubble terms against the stored results
import sympy as sp, pickle, sys, re
sys.path.insert(0,'../small_qT_limit')
from sympy import Rational as Ra
D,s,t,y,Q2=sp.symbols('D s t y Q2'); R=pickle.load(open('tree.pkl','rb')); x=Q2/(Q2+s)
f={}
for ch,av in (('qq',Ra(1,2)),('qg',Ra(1,2)),('gq',Ra(1,2))):   # 1/2: spin average of the quark, or 1/(D-2) at D=4 for the gluon
    G,P=[av*R[ch,p].subs(D,4) for p in ('G','PP')]
    f[ch,1]=sp.factor(sp.simplify(-G/2+2*x**2/Q2*P)); f[ch,2]=sp.factor(sp.simplify(12*x**3/Q2*P-x*G))
    print(ch,'f1(y=0) =',sp.factor(f[ch,1].subs(y,0))); print(ch,'f2(y=0) =',sp.factor(f[ch,2].subs(y,0)))
print('qq f1(y) =',f['qq',1]); print('qq f2(y) =',f['qq',2])
# stored LO (UU): F1 = -alphaS eq^2 (N^2-1) num/(2 Pi^2 s (Q^2+s)^2 N t);  mine: alphaS eq^2 CF/(2 Pi^2) f1
num=2*Q2**4+4*Q2*s**3+2*Q2**3*(3*s+t)+s**2*(s**2+t**2)+Q2**2*(7*s**2+2*s*t+t**2)
print('LO ratio stored/mine', sp.simplify((-num/(s*(Q2+s)**2*t))/(f['qq',1].subs(y,0)/2)))
print('x form', sp.simplify(f['qq',1].subs(y,0)-(-2)*num/(s*t*(Q2+s)**2)))
pickle.dump(f,open('lo.pkl','wb'))
import test_at_alpha_s2 as as2test
from mpmath import mp,mpf,pi,log,nstr
src=open('../small_qT_limit/test_at_alpha_s2.py').read()
ns={}; exec(compile(src.replace("'Nf': mpf(0)","'Nf': mpf(NF)").replace("if __name__","NF=0\nif __name__").replace("__main__","never"),'x','exec'),ns)
def hat(ch,a,nf): ns['NF']=nf; return ns['hat'](ch,*a)
val=lambda e,a: mpf(sp.Rational(e.subs({s:a[0],t:a[1],y:a[2],Q2:1})).p)/sp.Rational(e.subs({s:a[0],t:a[1],y:a[2],Q2:1})).q
CF=mpf(4)/3
for a in ((Ra(3),Ra(-1,2),Ra(1,3)),(Ra(61,20),Ra(-13,25),Ra(3,10))):
    am=tuple(mpf(z.p)/z.q for z in a); NV=mpf('0.7312345678912'); h1,h0=hat('qq',am,'0.7312345678912'),hat('qq',am,0)
    for r in (1,2):
        d=(h1['F%d'%r]-h0['F%d'%r])/NV; mine=CF/(2*pi**2)/(6*pi)/am[2]*val(f['qq',r],a)
        n2=mine*(log(am[2])-mpf(5)/3)/(3*pi)
        print(a,'F%d'%r,'Nf as^2: stored/mine',nstr(d/mine,22),' value',nstr(mine,15),'| Nf^2 as^3 predicted',nstr(n2,15))

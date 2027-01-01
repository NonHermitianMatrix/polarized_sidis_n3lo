# threshold_coefficients_explicit.py: explicit coefficients of L0 ... L3
# threshold_coefficients_explicit.py: the explicit coefficients of L_0..L_3 at order alpha_s^3 (report, Sec. on the NNLO threshold terms) against hat_as3_dist.m
import re, sympy as sp
N,Nf,LB=sp.symbols('N Nf LB',positive=True); lmt,ls,lu,lmu=sp.symbols('lmt ls lu lmu'); z2,z3=sp.symbols('z2 z3')
txt=re.sub(r'\s+',' ',open('../../results/alpha_s3/threshold_distributions.m').read().replace('\\\n',''))
def grab(ch,key):
    i=txt.index('"%s" -> <|'%ch); i=txt.index('"%s" -> {'%key,i)+len('"%s" -> {'%key); d=0; j=i; out=[]; st=i
    while True:
        c=txt[j]
        if c in '([{': d+=1
        elif c in ')]}':
            if d==0: out.append(txt[st:j]); return out
            d-=1
        elif c==',' and d==0: out.append(txt[st:j]); st=j+1
        j+=1
def sym(e):
    for a,b in (('Log[-t]','lmt'),('Log[s]','ls'),('Log[Q^2 + s + t]','lu'),('Log[mu]','lmu'),('Log[B]','LB'),('Zeta[2]','z2'),('Zeta[3]','z3'),('SUNN','N'),('^','**')): e=e.replace(a,b)
    return sp.sympify(e,locals=dict(N=N,Nf=Nf,LB=LB,lmt=lmt,ls=ls,lu=lu,lmu=lmu,z2=z2,z3=z3))
CA=N; CF=(N**2-1)/(2*N); b0=sp.Rational(11,3)*N-sp.Rational(2,3)*Nf; R=sp.Rational
Kc=(R(67,9)-2*z2)*CA-R(10,9)*Nf            # Gamma_1/Gamma_0
def coeffs(ch):
    Ca,Cb,CJ={'Hqq':(CF,CF,CA),'Hqg':(CF,CA,CF),'Hgq':(CA,CF,CF)}[ch]
    kap=2*Ca+2*Cb-CJ; Cs=(Ca+Cb-CJ)/2
    if CJ==CA: g0,g1,cJ=-b0, CA**2*(-R(1096,27)+R(22,3)*z2+16*z3)+CA*Nf/2*(R(368,27)-R(8,3)*z2)+2*CF*Nf, (R(67,9)-4*z2)*CA-R(10,9)*Nf
    else: g0,g1,cJ=-3*CF, CF**2*(-R(3,2)+12*z2-24*z3)+CF*CA*(-R(1769,54)-R(22,3)*z2+40*z3)+CF*Nf/2*(R(242,27)+R(8,3)*z2), CF*(7-4*z2)
    gS=Cs*CA*(28*z3-R(808,27)+R(22,3)*z2)+Cs*Nf/2*(R(224,27)-R(8,3)*z2); cS=6*z2*Cs
    LJ=2*lmu; X=lmu-(lu-ls-lmt)/2            # L_J = l - LJ, L_S = l - X   (B = 1)
    A2=2*kap; A1=-4*CJ*LJ-16*Cs*X+g0; A0=2*CJ*LJ**2+8*Cs*X**2-g0*LJ+cJ+cS
    e3=-R(2,3)*b0*(CJ+8*Cs)
    e2=2*b0*(CJ*LJ+8*Cs*X)+2*Kc*(CJ+4*Cs)-b0*g0/2
    e1=-2*b0*(CJ*LJ**2+8*Cs*X**2)-4*Kc*(CJ*LJ+4*Cs*X)+b0*g0*LJ+g1-b0*cJ+2*(gS-b0*cS)
    U1=[A1,2*A2]
    U2=[A1*A0+e1-3*z2*(A2*A1+e3)+4*z3*A2**2, A1**2+2*A2*A0+2*e2-6*z2*A2**2, 3*(A2*A1+e3), 2*A2**2]
    return U1,U2
for ch in ('Hqq','Hqg','Hgq'):
    U1,U2=coeffs(ch); a,b=grab(ch,'U1'),grab(ch,'U2')
    print(ch,'order as^2:',[sp.simplify(sp.expand(sym(a[i]).subs(LB,0)-U1[i])) for i in (0,1)],' order as^3 L0..L3:',[sp.simplify(sp.expand(sym(b[i]).subs(LB,0)-U2[i])) for i in range(4)],flush=True)

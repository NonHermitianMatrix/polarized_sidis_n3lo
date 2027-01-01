# threshold_numbers.py: numbers of the coefficients of L0 ... L3 quoted in the report
# threshold_numbers.py: numbers quoted in the NNLO results section: L_0..L_3 at (s,t)=(3,-1/2) and the sizes of the NLO and NNLO terms at s23>0
import re
from mpmath import mp, mpf, log, pi, zeta, polylog, nstr
mp.dps=25
txt=re.sub(r'\s+',' ',open('../../results/alpha_s3/threshold_distributions.m').read().replace('\\\n',''))
def arg(i):   # text from i to the matching end (',' or closing bracket at depth 0)
    d=0; j=i
    while True:
        c=txt[j]
        if c in '([{': d+=1
        elif c in ')]}':
            if d==0: return txt[i:j]
            d-=1
        elif d==0 and (c==',' or txt.startswith('|>',j)): return txt[i:j]
        j+=1
def split(e):
    out=[];d=0;st=0
    for j,c in enumerate(e):
        if c in '([{': d+=1
        elif c in ')]}': d-=1
        elif c==',' and d==0: out.append(e[st:j]); st=j+1
    return out+[e[st:]]
def num(e,Nf,s,t):
    e=e.replace('[','(').replace(']',')').replace('^','**'); e=re.sub(r'(?<![\w.])(\d+)(?![\w.])',r'M(\1)',e)
    return eval(e,dict(M=mpf,Q=mpf(1),s=mpf(s),t=mpf(t),SUNN=mpf(3),Nf=mpf(Nf),alphaS=mpf(1),eq=mpf(1),mu=mpf(1),B=mpf(1),Log=log,Pi=pi,Zeta=lambda n:zeta(int(n)),PolyLog=lambda n,x:polylog(int(n),x)))
s,t=3,mpf(-1)/2; a=1/(4*pi)
for ch in ('Hqq','Hqg','Hgq'):
    b=txt.index('"%s" -> <|'%ch)
    U={k:arg(txt.index('"%s" -> {'%k,b)+len('"%s" -> '%k)) for k in ('U1','U2')}
    f=txt.index('"F1" -> <|',b); 
    h0=arg(txt.index('"H0" -> ',f)+8); h1=arg(txt.index('"aH1" -> ',f)+9); print(ch,'first spin pair:',txt[f:f+30])
    for r,F in (('F1',f),('F2',txt.index('"F2" -> <|',b))):
        h0=arg(txt.index('"H0" -> ',F)+8); h1=arg(txt.index('"aH1" -> ',F)+9)
        val={}
        for Nf in (0,1,2):
            u1=[num(x,Nf,s,t) for x in split(U['U1'].strip()[1:-1])]; u2=[num(x,Nf,s,t) for x in split(U['U2'].strip()[1:-1])]
            H0=num(h0,Nf,s,t); H1=num(h1,Nf,s,t); val[Nf]=[a*H1*x+a*a*H0*z for x,z in zip(u1,u2)]
        for n in (3,2,1,0):
            c0=val[0][n]; c2=(val[2][n]-2*val[1][n]+c0)/2; c1=val[1][n]-c0-c2
            print(ch,r,'L%d'%n,nstr(c0,10),nstr(c1,10),'Nf',nstr(c2,10),'Nf^2',flush=True)

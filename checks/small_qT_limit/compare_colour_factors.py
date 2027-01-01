# compare_colour_factors.py: comparison, colour factor by colour factor
# colour.py <channel> <mono>: colour decomposition (powers of N) of hat - prediction at the two near-edge points, F1, Nf = cm1 = 0
import re, sys
from mpmath import mp, mpf, matrix, lu_solve, nstr, log, pi
from tmd_factorization import predict
import tmd_factorization as tmdlib
tmdlib.NT=160
mp.dps=50
ch,mono=sys.argv[1],sys.argv[2]
def hats(fn):
    t=open(fn).read().replace('\\\n',''); t=re.sub(r'\s+',' ',t); i=t.index('"hats" ->'); i=t.index('"%s" -> <|'%ch,i); i=t.index('"F1" -> ',i)+8
    j=t.index('"F2" ->',i); e=t[i:j].rstrip().rstrip(',')
    e=re.sub(r'`[\d.]*','',e).replace('*^','e').replace('^','**').replace('[','(').replace(']',')')
    e=re.sub(r'(?<![\w.])(\d+\.?\d*(?:e-?\d+)?)(?![\w.])',r'M("\1")',e); e=re.sub(r'\*\*M\("(\d+)"\)',r'**\1',e)
    return compile(e,'h','eval')
def val(c,N,cm2): return eval(c,dict(M=mpf,SUNN=mpf(N),Nf=mpf(0),cm1=mpf(0),cm2=mpf(cm2),Pi=pi))
Ns=[2,3,4,5,6,7,8]; pw=[-3,-2,-1,0,1,2,3]
s,t=mpf(61)/20,-mpf(13)/25; x=1/(1+s)
for fn,y in (('hat518_61o20_m13o25_317o200.m',mpf(317)/200),('hat518_61o20_m13o25_158599o100000.m',mpf(158599)/100000)):
    c=hats(fn); de=-(s*t+y); z=(s+1+t-y)/(s+1); q2=de/(z*(s+1)); d,h,p=[],[],[]
    for N in Ns:
        a=val(c,N,0) if mono=='1' else val(c,N,1)-val(c,N,0)
        b=2/z*predict(x,z,q2,0,N)[ch][3][mono]; h.append(a*de); p.append(b*de); d.append((a-b)*de)
    A=matrix([[mpf(N)**k for k in pw] for N in Ns]); f=lambda v: [nstr(u,8) for u in lu_solve(A,matrix(v))]
    print(ch,mono,'delta',nstr(de,3),'lnq2',nstr(log(q2),6)); print('  N^',pw); print('  hat ',f(h)); print('  pred',f(p)); print('  diff',f(d),flush=True)

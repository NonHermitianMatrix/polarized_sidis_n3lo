# starting_value_in_words.py: the starting value as a sum of iterated integrals
import sys; sys.argv=['x']
import solve_in_polylogarithms
from solve_in_polylogarithms import *
import pickle, re as _re
NT,CO=pickle.load(open('NT.pkl','rb')); CONS.update(CO)
from read_series import rd
def rdk(fn,key):
    t=_re.sub(r'\\\n','',open(fn).read()); t=_re.sub(r'\s+',' ',t); i=t.index('"%s" -> '%key); i=t.index('->',i)+2; 
    ends=[x for x in (t.find('|>',i),t.find('}',i)) if x>0]; o={}
    for a,v,ex in _re.findall(r'(-?\d) -> (-?\d*\.\d+)`[\d.]*(\*\^-?\d+)?',t[i:min(ends)]): o[int(a)]=mpf(v)*(mpf(10)**int(ex[2:]) if ex else 1)
    return o
mp.dps=110
gb=rdk('Kfam/F12_y1top_base.hz100.m','g'); seg=rdk('Kfam/F12_ztop_3_m1o2_1o100.hz100.m','segI')
print({k:nstr(v,20) for k,v in gb.items()},{k:nstr(v,20) for k,v in seg.items()})
def setpt(name,Y): nd[name]=(Y,{},{}); YS[name]=nstr(Y,105)
setpt('A',mpf(1)/3); setpt('B',mpf(1)/100)
def gval(name,extra=mpf(0)):
    Y=nd[name][0]; out={}
    L=log(Y*(3-Y))
    from mpmath import factorial
    for lam in (-3,-1):
        a=L+lam*log(Y)
        for k in range(-2,1):
            v=fnum(NT[(lam,k)],name) if NT.get((lam,k)) else mpf(0)
            if lam==-3 and k==0: v+=extra
            for p in range(0,1-k): 
                if k+p<=0: out[k+p]=out.get(k+p,mpf(0))+v*a**p/factorial(p)
    return {k:v*pi for k,v in out.items()}
if __name__=='__main__':
    gA=gval('A'); print({k:nstr(v,20) for k,v in gA.items()}); print('differences to the stored g:',{k:nstr(gA[k]-gb[k],5) for k in gA})
    x=(gb[0]-gA[0])/pi; gB=gval('B',x); print('c =',nstr(x,30)); print('g(1/100)-g(1/3)-seg:',{k:nstr(gB[k]-gb[k]-seg[k],5) for k in gB})
    B=[((),mpf(1))]+[(m,cnum(m)) for m in MON[1]+MON[2]]
    mp.dps=88; r=pslq([x]+[b for _,b in B],maxcoeff=10**7,maxsteps=10**6); print({b[0]:R(-q,r[0]) for b,q in zip(B,r[1:]) if q} if r else None)

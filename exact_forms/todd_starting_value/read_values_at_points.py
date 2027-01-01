# read_values_at_points.py: reader of the values of the integrals at single points
# reader of the class parts "fcl" of a node file: {lam:{pw:{master index: {order: complex}}}}
import re, sys
from mpmath import mp, mpf, mpc
mp.dps=110
def parse(fn):
    t=re.sub(r'\\\n','',open(fn).read()); t=re.sub(r'\s+',' ',t); t=re.sub(r'``?-?[\d.]*','',t); i=t.index('"fcl" -> ')+9
    tok=re.compile(r'\s*(<\||\|>|->|\*\^-?\d+|-?\d+\.\d*(?:``?-?[\d.]+)?|\d+|[A-Za-z]+|[{}(),+\-*/^])')
    pos=i
    def nxt():
        nonlocal pos
        m=tok.match(t,pos); pos=m.end(); return m.group(1)
    def peek(): return tok.match(t,pos).group(1)
    def assoc():
        nxt(); o={}
        while peek()!='|>':
            if peek()==',': nxt()
            k=''
            while peek()!='->': k+=nxt()
            nxt(); o[int(k)]=val()
        nxt(); return o
    def val():
        if peek()=='<|': return assoc()
        if peek()=='{':
            nxt(); l=[]
            while peek()!='}':
                if peek()==',': nxt()
                l.append(val())
            nxt(); return l
        e=''; dep=0
        while True:
            p=peek()
            if dep==0 and p in (',','}','|>'): break
            if p=='(': dep+=1
            if p==')': dep-=1
            e+=nxt()
        return e
    fc=val()
    ysm=re.search(r'"ys" -> \{(\d+)/(\d+)\}',t); Y=mpf(int(ysm.group(1)))/int(ysm.group(2))
    pr=re.search(r'"pRow" -> \{([^}]*)\}',t); 
    pr=[int(x) for x in pr.group(1).split(',')] if pr else None
    return Y,fc,pr,{k:re.search(r'"%s" -> (-?\d+)'%k,t).group(1) for k in ('kmin','kmax','shift')}
def ser(e):
    # expression: sum of c*eps^k with c real/complex -> {k: mpc}
    if e in ('0',''): return {}
    e=re.sub(r'``?-?[\d.]+','',e); e=re.sub(r'(\d+\.\d*|\d+)\*\^(-?\d+)',r'\1E\2',e)
    s=re.sub(r'(?<![\w.^])(\d+\.?\d*(?:E-?\d+)?)',r'_M("\1")',e).replace('^','**').replace('_M("','mpf("')
    class S(dict): pass
    class L:
        def __init__(s,d): s.d=d
        def __add__(a,b): b=b if isinstance(b,L) else L({0:mpc(b)}); o=dict(a.d); 
        # filled below
    def mul(a,b):
        a=a if isinstance(a,L) else L({0:mpc(a)}); b=b if isinstance(b,L) else L({0:mpc(b)}); o={}
        for i,x in a.d.items():
            for j,z in b.d.items(): o[i+j]=o.get(i+j,0)+x*z
        return L(o)
    def add(a,b,sg=1):
        a=a if isinstance(a,L) else L({0:mpc(a)}); b=b if isinstance(b,L) else L({0:mpc(b)}); o=dict(a.d)
        for j,z in b.d.items(): o[j]=o.get(j,0)+sg*z
        return L(o)
    L.__add__=lambda a,b:add(a,b); L.__radd__=lambda a,b:add(b,a); L.__sub__=lambda a,b:add(a,b,-1); L.__rsub__=lambda a,b:add(b,a,-1)
    L.__mul__=mul; L.__rmul__=lambda a,b:mul(b,a); L.__neg__=lambda a:mul(L({0:mpc(-1)}),a)
    L.__truediv__=lambda a,b: mul(a,L({-k:1/v for k,v in b.d.items()})) if isinstance(b,L) else mul(a,1/mpc(b)); L.__rtruediv__=lambda a,b: mul(b,L({-k:1/v for k,v in a.d.items()}))
    L.__pow__=lambda a,n: L({k*n:v**n for k,v in a.d.items()})
    r=eval(s.replace('**(','**(').replace('E-','e-').replace('E','e'),{'mpf':mpf,'eps':L({1:mpc(1)}),'I':mpc(0,1)})
    return r.d if isinstance(r,L) else {0:mpc(r)}
if __name__=='__main__':
    Y,fc,pr,k=parse(sys.argv[1]); print(mp.nstr(Y,20),k,{l:{p:len(v) for p,v in x.items()} for l,x in fc.items()}); print(pr[:20] if pr else None)
    print([str(v)[:80] for v in fc[-1][0][:3]])

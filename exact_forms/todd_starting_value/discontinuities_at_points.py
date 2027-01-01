# discontinuities_at_points.py: discontinuities of the 23 integrals at single points, used for the integration constants
# numerical Im of the 23 absorptive masters at the nodes, per class: AN[node] = (Y, {iv:{(lam,pw):{order:Im}}}, exact orders)
import re,pickle,sys
from read_values_at_points import *
ms=[tuple(map(int,x.split(','))) for x in re.findall(r'F12\[([-\d,]+)\]',open('Kfam/F12_sl_disc.m').read().replace('\n','').split('"Masters"')[1].split('}')[0].replace(' ',''))]
from block_system import nz
def load(k):
    Y,fc,pr,kk=parse('Kfam/F12_slnb_tr200.m.nz%s'%k); E=int(kk['kmax'])+int(kk['shift']); out={}; ex={}
    for i,m in enumerate(ms):
        o={}
        for lam in fc:
            for pw in fc[lam]:
                s={a:b.imag for a,b in ser(fc[lam][pw][i]).items()} if fc[lam][pw][i]!='0' else {}
                s={a:b for a,b in s.items() if abs(b)>mpf(10)**-60}
                if s: o[(lam,pw)]=s
        if o: out[m]=o; ex[m]=E-pr[i]
    return Y,out,ex
if __name__=='__main__':
    r={k:load(k) for k in sys.argv[1:]}; pickle.dump(r,open('ims.pkl','wb'))
    for k,(Y,o,ex) in r.items():
        print(k,mp.nstr(Y,12),len(o))
        for m in sorted(o,key=lambda v:(sum(i>0 for i in v),v)): print(m,nz(m),ex[m],{q:{a:mp.nstr(b,8) for a,b in s.items() if a<=1} for q,s in o[m].items()})
        break

# read_series.py: reader of the numerical starting value
import re
from mpmath import mp, mpf, pi, log, pslq, nstr
mp.dps=90
def rd(fn,key):
    t=re.sub(r'\\\n','',open(fn).read()); t=re.sub(r'\s+',' ',t); i=t.index('"%s" -> '%key); j=t.index('|>',i); out={}
    for o,v,e in re.findall(r'(-?\d) -> (-?\d*\.\d+)`[\d.]*(\*\^-?\d+)?',t[i:j]): out[int(o)]=mpf(v)*(mpf(10)**int(e[2:]) if e else 1)
    return out
base=rd('Kfam/F12_y1top_base.hz100.m','g')
P={(3,'-1/2','1/3'):base,('61/20','-13/25','3/10'):rd('Kfam/F12_ztop_61o20_m13o25_3o10.hz100.m','g')}

# block_system.py: the differential equations of the 23 integrals with a discontinuity, ordered in blocks
import re, sympy as sp, pickle
y,e,d=sp.symbols('y e d')
exec(open('read_derivative_table.py').read().replace('print(','(lambda *a:None)('))
has=lambda iv,c: any(iv[a-1]>0 and iv[b-1]>0 for a,b in c)
def nz(iv): return (iv[1]>0 and iv[3]>0 and has(iv,[(5,8),(5,9)])) or (iv[5]>0 and iv[7]>0 and has(iv,[(1,4),(1,9)]))
dm=[tuple(map(int,x.split(','))) for x in re.findall(r'\{([-\d, ]+)\}',open('kf/F12/der_map.m').read().replace('\n',''))]
row={dm[int(k[1:-1].replace(',',''))-1]:v for k,v in ent.items()}
def P(s): return sp.sympify(s.replace('^','**'),locals={'s23':y,'d':d})
T=(1,)*9
rt={}
for m in re.finditer(r'CO\[AMP\[0,0,1\],F12\[([-\d,]+)\]\]\s*=\s*(.*?);',open('kf/F12_hd/K_ampE_base_y.txt').read(),re.S): rt[tuple(map(int,m.group(1).split(',')))]=m.group(2).replace('\n','')
def cat(iv):
    h1=has(iv,[(5,8),(5,9)]); p2=iv[5]>0 and iv[7]>0; h2=has(iv,[(1,4),(1,9)])
    if not h1: return 0
    if not (p2 and h2): return 1
    sw=iv[4:8]+iv[0:4]+iv[8:]
    if sw==iv and iv[2]==0 and iv[6]==0: return sp.Rational(1,2)
    return 'prod'
use=[m for m in rt if m!=T and cat(m)!=0]
if __name__=='__main__':
    print(len(rt),len(use),[ (m,cat(m)) for m in use if cat(m)!=1])
    need=set(m for m in use if cat(m)!='prod')|{(1,1,1,1,1,0,0,1,0),(0,1,0,1,1,1,1,1,0),(0,1,0,1,1,0,0,1,0)}
    todo=list(need); 
    while todo:
        m=todo.pop()
        for x in row[m]:
            if nz(x) and x not in need: need.add(x); todo.append(x)
    order=sorted(need,key=lambda v:(sum(i>0 for i in v),v)); print('closure',len(order))
    for m in order:
        dep=[x for x in row[m] if nz(x) and x!=m]
        dg=sp.factor(P(row[m][m]).subs(d,4-2*e)) if m in row[m] else 0
        print(m,cat(m),'T-row' if m in use else '',len(dep),sp.apart(dg,y) if dg!=0 else 0)

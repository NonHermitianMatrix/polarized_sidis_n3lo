import re, sympy as sp
exec(open('sub.py').read().replace('print(','(lambda *a:None)('))
ms=[tuple(map(int,x.split(','))) for x in re.findall(r'F12\[([-\d, ]+)\]',open('Kfam/F12_sl_disc.m').read().replace('\n','').split('"Masters"')[1].split('}')[0].replace(' ',''))]
print('masters',len(ms),'rows',len(ent)); names={}
pat=re.compile(r'CO\[DER\[1,(\d+),(\d+)\]'); 
# which integral is differentiated? sectors/seed numbering -> look at rows with homogeneous diag
has=lambda iv,c: any(iv[a-1]>0 and iv[b-1]>0 for a,b in c)
def nz(iv): return (iv[1]>0 and iv[3]>0 and has(iv,[(5,8),(5,9)])) or (iv[5]>0 and iv[7]>0 and has(iv,[(1,4),(1,9)]))
ks=list(ent); print(ks[:12], max(len(v) for v in ent.values()))
allm=set(m for v in ent.values() for m in v); print('distinct on rhs',len(allm), 'in ms', len([m for m in allm if m in ms]))
print('nz masters', sum(nz(m) for m in ms))

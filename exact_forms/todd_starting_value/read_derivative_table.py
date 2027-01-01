# read_derivative_table.py: reads the table of derivatives of the integrals of family F12
import re
t=open('kf/F12/K_der_sl.txt').read(); 
ent={}
for m in re.finditer(r'CO\[(?:AMP|DER|F12)?([^=]*?),F12\[([-\d,]+)\]\]\s*=\s*(.*?);',t,re.S):
    ent.setdefault(m.group(1),{})[tuple(map(int,m.group(2).split(',')))]=m.group(3).replace('\n','')
print(len(ent), list(ent)[:5])

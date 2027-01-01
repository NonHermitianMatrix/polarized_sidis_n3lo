# write_starting_value.py: writes starting_value_exact.m
import pickle, sympy as sp
res=pickle.load(open('gexact.pkl','rb')); R=sp.Rational
def ma(kk): 
    o=[]
    for a in kk: o.append('PolyLog[2, %s]'%a[1] if isinstance(a,tuple) else 'Pi^2/6' if a=='z2' else 'Log[%s]'%a[1:])
    return '*'.join(o) or '1'
def tx(kk):
    from collections import Counter
    c=Counter(kk); o=[]
    for a,m in c.items():
        o.append(('\\mathrm{Li}_2(%s)'%sp.latex(a[1],fold_short_frac=True).replace('\\frac','\\tfrac') if isinstance(a,tuple) else '\\tfrac{\\pi^2}{6}' if a=='z2' else '\\ln%s%s'%('^2' if m==2 else '\\,',a[1:]) ))
    return ''.join(o)
f=open('starting_value_exact.m','w'); f.write('(* starting value of the extra T-odd function: g(3,-1/2,1/3) = Y1(T)/H, coefficients of eps^-2, eps^-1, eps^0; exact (2026-12-31, todd_exact/convert_to_dilogarithms.py) *)\n<|"point" -> {3, -1/2, 1/3}, "gExact" -> <|')
f.write(', '.join('%d -> Pi*(%s)'%(k,' + '.join('(%s)*%s'%(v,ma(kk)) for kk,v in sorted(res[k].items(),key=lambda z:(len(z[0]),str(z[0]))))) for k in (-2,-1,0))+'|>|>\n'); f.close()
for k in (-2,-1,0): print(k,' '.join(('+' if v>0 else '-')+sp.latex(abs(R(v))).replace('\\frac','\\tfrac')+tx(kk) for kk,v in sorted(res[k].items(),key=lambda z:(len(z[0]),str(z[0])))))

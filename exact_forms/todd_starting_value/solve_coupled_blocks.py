# solve_coupled_blocks.py: rational solutions of the coupled blocks
import sympy as sp, pickle
from block_system import y,e
order,B=pickle.load(open('B.pkl','rb'))
def ratsol(M0,den,deg):
    # rational solutions v = p(y)/den of v' = M0 v
    n=M0.shape[0]; c=sp.symbols('c0:%d'%(n*(deg+1))); v=sp.Matrix([sum(c[i*(deg+1)+k]*y**k for k in range(deg+1))/den for i in range(n)])
    eqs=[]
    for r in (v.diff(y)-M0*v):
        eqs+=sp.Poly(sp.numer(sp.together(r)),y).coeffs()
    s=sp.linsolve(eqs,c); s=list(s)[0]; free=sorted(set().union(*[x.free_symbols for x in s]),key=str)
    return [sp.simplify(v.subs(dict(zip(c,s))).subs({g:int(g==f) for g in free})) for f in free]
for a,b in (((0,1,0,1,1,0,1,0,1),(-1,1,0,1,1,0,1,0,1)),((1,1,0,1,1,0,1,1,1),(1,1,-1,1,1,0,1,1,1))):
    M0=sp.Matrix(2,2,lambda i,j:sp.together(B[(a,b)[i]].get((a,b)[j],sp.Integer(0)).subs(e,0)))
    for den,deg in ((y*(2*y-3)*(2*y-7)*(2*y+1)**3,8),):
        for v in ratsol(M0,den,deg): print(a,v.applyfunc(sp.factor).T)

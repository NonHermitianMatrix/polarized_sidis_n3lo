# basis_change.py: change of basis that removes the diagonal parts
# basis M = U n with n' = C(y,eps) n, C at eps^0 without a diagonal part
import sympy as sp, pickle
from block_system import y,e,rt,P,d,T,cat,use,nz
from solve_blocks import ts
order,B=pickle.load(open('B.pkl','rb'))
a1,b1,a2,b2=(0,1,0,1,1,0,1,0,1),(-1,1,0,1,1,0,1,0,1),(1,1,0,1,1,0,1,1,1),(1,1,-1,1,1,0,1,1,1)
def hom(f):  # exp Int f, f = sum of simple poles with integer residues in dlog form
    h=sp.Integer(1); f=sp.apart(sp.together(f),y)
    for tm in sp.Add.make_args(f):
        if tm==0: continue
        nu,de=sp.fraction(sp.together(tm)); c=sp.simplify(nu/sp.diff(de,y)); assert c.is_Integer,(tm,c); h*=de**c
    return h
U={}   # U[m]={n-index: rational}
for m in order:
    if m in (a1,b1,a2,b2): continue
    U[m]={m:hom(B[m].get(m,sp.Integer(0)).subs(e,0))}
for a,b,v in ((a1,b1,(-1/(2*y+1),(4*y**3-28*y**2+65*y-24)/(2*y+1)**3)),(a2,b2,(6/(y*(2*y-3)),1/y))):
    tr=sp.together((B[a][a]+B[b][b]).subs(e,0)); w=hom(sp.together(tr-sp.diff(v[0],y)/v[0]))
    U[a]={a:v[0]}; U[b]={a:v[1],b:w}
n=len(order); ix={m:i for i,m in enumerate(order)}
Um=sp.zeros(n); 
for m in order:
    for x,v in U[m].items(): Um[ix[m],ix[x]]=v
# inverse by blocks
Ui=sp.zeros(n)
for m in order:
    if len(U[m])==1: Ui[ix[m],ix[m]]=1/U[m][m]
for a,b in ((a1,b1),(a2,b2)):
    i,j=ix[a],ix[b]; Ui[j,j]=1/U[b][b]; Ui[j,i]=-U[b][a]/(U[a][a]*U[b][b])
Bm=sp.Matrix(n,n,lambda i,j:B[order[i]].get(order[j],sp.Integer(0)))
C=(Ui*(Bm*Um-Um.diff(y))).applyfunc(lambda f:sp.factor(sp.together(f)))
CC={}
for i in range(n):
    for j in range(n):
        if C[i,j]!=0:
            CC[(i,j)]=ts(C[i,j],0,5)
if __name__=='__main__':
    for i in range(n):
        dg=CC.get((i,i),{}); print(i,order[i],'h',U[order[i]], 'diag', {k:sp.apart(v,y) for k,v in dg.items() if k<3}); 
        print('     deps',{j:{k:sp.apart(v,y) for k,v in CC[(i,j)].items() if k<=0} for j in range(n) if (i,j) in CC and j!=i})
    pickle.dump((order,U,CC),open('C.pkl','wb'))

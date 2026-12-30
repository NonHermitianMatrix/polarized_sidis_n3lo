import tmdlib; from tmdlib import *
from mpmath import quad, polylog, nstr
tmdlib.NT=160; x=mpf('0.48'); H=HPL(x)
def h(w,x):
    if not w: return mpf(1)
    if all(a==0 for a in w): return log(x)**len(w)/mp.factorial(len(w))
    f={0:lambda t:1/t,1:lambda t:1/(1-t),-1:lambda t:1/(1+t)}[w[0]]
    return quad(lambda t:f(t)*h(w[1:],t),[0,x])
mp.dps=18
for w in ((-1,),(0,-1),(-1,0),(1,0),(0,1,0),(-1,0,0)): print(w,nstr(H(*w)-h(w,x),5))
print('H(-1,-1,0)',nstr(H(-1,-1,0)-quad(lambda t:(polylog(2,-t)+log(t)*log(1+t))/(1+t),[0,x]),5),' H(-1,0,1)',nstr(H(-1,0,1)-quad(lambda t:polylog(2,t)/(1+t),[0,x]),5))

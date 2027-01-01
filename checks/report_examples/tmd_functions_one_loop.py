# tmd_functions_one_loop.py: one-loop TMD functions
# tmd_functions_one_loop.py: one-loop TMD functions and the order as^2 small-q_T formula in explicit form
import sys; sys.path.insert(0,'../small_qT_limit')
import tmd_factorization as T
from mpmath import *
mp.dps=40; T.NT=200
x,z=mpf(1)/4,mpf('0.6')
f={k:T.split(v)[1] for k,v in T.load('TMDPDF.m','TMDpdf','x',x,0).items()}; g={k:T.split(v)[1] for k,v in T.load('TMDFF.m','TMDFF','z',z,0).items()}
CF,TF=mpf(4)/3,mpf(1)/2; L=log(z)
Pqq=lambda u:2*CF*(1+u*u)/(1-u); Pqg=lambda u:2*TF*(u*u+(1-u)**2); Pgq=lambda u:2*CF*(1+(1-u)**2)/u
print('f_qq L:',f['qq'][1]/-Pqq(x),' const/(2CF(1-x)):',f['qq'][0]/(2*CF*(1-x)))
print('f_qg L:',f['qg'][1]/-Pqg(x),' const/(4TF x(1-x)):',f['qg'][0]/(4*TF*x*(1-x)))
print('g_qq keys',{k:nstr(v,12) for k,v in g['qq'].items()},'z^2*L/-P',z**2*g['qq'][1]/-Pqq(z),'(z^2 const - 2P ln z)/(2CF(1-z)):',(z**2*g['qq'][0]-2*Pqq(z)*L)/(2*CF*(1-z)), (z**2*g['qq'][0]+2*Pqq(z)*L)/(2*CF*(1-z)))
print('g_gq keys',{k:nstr(v,12) for k,v in g['gq'].items()},'z^2*L/-P',z**2*g['gq'][1]/-Pgq(z),(z**2*g['gq'][0]-2*Pgq(z)*L)/(2*CF*z),(z**2*g['gq'][0]+2*Pgq(z)*L)/(2*CF*z))
# Fourier formula: check by differentiating the generating function; numeric Hankel test for eta=-0.6
q=mpf('1.3'); b0=2*exp(-euler); eta=mpf('-0.6')
num=quadosc(lambda b:b*besselj(0,b*q)*(b*b/b0**2)**eta,[0,inf],omega=q)/(2*pi); an=-eta/(pi*q*q)*exp(2*euler*eta)*gamma(1+eta)/gamma(1-eta)*q**(-2*eta)
print('Fourier',num/an); print('FT table',[[nstr(c,8) for c in r] for r in T.FT[:5]])

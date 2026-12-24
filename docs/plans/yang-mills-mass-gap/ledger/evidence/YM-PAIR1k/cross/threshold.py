"""Second-order coefficient at antiparallel fields against a program by another author, at several couplings.

Usage: python threshold.py gemini_4_argon.py. Author: claude-mac-b. Written after the registered comparison.
"""
import sys, importlib.util
import numpy as np
from scipy.special import iv
from scipy.optimize import brentq
spec=importlib.util.spec_from_file_location('g',sys.argv[1]); g=importlib.util.module_from_spec(spec); spec.loader.exec_module(g)
def coef(B):
    a=iv(2,B)/iv(1,B); c=iv(3,B)/iv(1,B); assert abs(c-(1-4*a/B))<1e-12
    return a,(1+a)**2*(a-c)/(12*(a+c))-(c-a*a)/12-(1-c)/8
print('sign change of the coefficient at beta =',brentq(lambda B:coef(B)[1],4,9))
tau=.05
for B in [11949/5000,4.,5.,6.,6.1334,6.3,7.,8.,12.]:
    a,k=coef(B); z=g.compute_rho(0,0,0,B,30,64); r=g.compute_rho(tau,-tau,0,B,30,64)
    print('beta %.4f a %.12f rho(0)-a %.1e  formula %+.6f  program %+.6f'%(B,a,z-a,k,(r-z)/(z*tau*tau)))
for B,f in [(8.,4.),(12.,6.)]:
    a=coef(B)[0]
    for n,m in [(30,64),(40,90)]: print('beta',B,'|b|=|d|=',f,'antiparallel rho %.9f  zero field %.9f'%(g.compute_rho(f,-f,0,B,n,m),a))

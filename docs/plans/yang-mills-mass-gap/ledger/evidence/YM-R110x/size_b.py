"""How large must b be?  (Section 6 of YM-R110x-small-torus-theorem.md)
All constants that the proof calls C are set to one; P is the smallest period allowed by (2).
A: large plaquettes: 162 P^4 log b < lam' mu^2            (lam' = 1, 1/16, 1/32)
B: main term of (5): P^22 mu^3 b^(-1/2) < 1
C: not a condition of the text.  The formal proof uses the cruder tail 2^(12|X|) exp(-mu^2/P^2)
   (gint_tail in Gauss.lean):  12*36*P^4*log 2 < mu^2 / P^2
"""
from math import log, exp, pi, sin, sqrt
def P(L): return 100*(L*L+1)
def lm(L): return log(L)**2          # log mu
def root(f, a, b):
    # f < 0 below the root and > 0 above; the condition fails below and holds above
    for _ in range(200):
        m=(a+b)/2
        if f(m)>0: b=m
        else: a=m
    return b
for lamp in (1,1/16,1/32):
    f=lambda L: 2*lm(L)+log(lamp)-log(162)-4*log(P(L))-log(L)
    L=root(f,10,1e6); print("A lam'=%-8.5f log b > %.0f   b > 10^%.0f"%(lamp,L,L/log(10)))
f=lambda L: L/2-22*log(P(L))-3*lm(L)
L=root(f,200,1e6); print("B            log b > %.0f   b > 10^%.0f"%(L,L/log(10)))
f=lambda L: 2*lm(L)-4*log(P(L))-log(12*36*log(2))-2*log(P(L))
L=root(f,10,1e9); print("C            log b > %.0f   b > 10^%.0f"%(L,L/log(10)))
# signs: all conditions are monotone above the root
for g,name in ((lambda L:2*lm(L)-log(162)-4*log(P(L))-log(L),'A'),(lambda L:L/2-22*log(P(L))-3*lm(L),'B'),(lambda L:2*lm(L)-6*log(P(L))-log(12*36*log(2)),'C')):
    vals=[g(10**k) for k in (3,3.5,4,5,6,8)]
    print(name,["%.1f"%v for v in vals])
# the sum of Lemma 11 and the sequence of the free part at finite l
def kap(c,N=12):
    s=0
    for a in range(-6*N,6*N+1):
        for m3 in range(-N,N+1):
            for m4 in range(-N,N+1):
                if m3%2==0 and m4%2==0: continue
                x=pi*sqrt((a/3)**2+m3*m3+m4*m4)
                if c*x>40: continue
                s+=2*log((1+exp(-c*x))/(1-exp(-c*x)))
    return s
print("kappa_inf = %.7f"%kap(3))

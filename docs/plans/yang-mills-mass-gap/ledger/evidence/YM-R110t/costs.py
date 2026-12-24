"""YM-R110t: constants.
1. Limit b -> infinity of the cost for the boxes (c l,2c l),(2c l,2c l); K = 4c^2 copies; Q = 12/5 * bound for kappa^(0);
   lower bound -log(Q)/c for gap*l; size 3KQ of the volume error (Proposition 3 with i = 0).
2. The numbers in the proofs of Propositions 2, 3 and 9.
3. Upper bound for gap*l at large b for ONE fixed group, from the two-point function of sin X(f), f a Gaussian of width w
   (illustration only: the note needs compact support).
"""
import math
def kappa_inf(c,cut=36.0):
    y0=c*math.pi; R=(y0+cut)/y0; M=int(R)+1; M2=int(c*R)+1; tot=0.
    for m3 in range(-M,M+1):
        for m4 in range(-M,M+1):
            if m3%2==0 and m4%2==0: continue
            for m2 in range(-M2,M2+1):
                y=y0*math.sqrt((m2/c)**2+m3*m3+m4*m4)
                if y<=y0+cut: tot+=4*math.atanh(math.exp(-y))
    return tot
def C(t,w,L):   # free field of mass pi on a circle of length L, both arguments smeared with a Gaussian of width w
    s=0.
    for k in range(-int(8/w*L/(2*math.pi))-1,int(8/w*L/(2*math.pi))+2):
        p=2*math.pi*k/L; om=math.sqrt(p*p+math.pi**2); s+=math.exp(-p*p*w*w-t*om)/(2*om)/L
    return s
def upper(c,err):
    best=(99,)
    for w in (.03,.06):
        tab={t:C(t,w,2*c) for t in [.25*j for j in range(0,4*(c-1)+1)]}; C0=C(0.,w,2*c)
        for a in (.5,1.,2.,4.,8.,16.,32.):
            G={t:math.exp(-a*C0)*math.sinh(a*v) for t,v in tab.items()}
            for t1 in G:
                for t2 in G:
                    if t2<=t1 or G[t2]-err-err**2<=0 or t1<.25: continue
                    best=min(best,(math.log((G[t1]+err)/(G[t2]-err-err**2))/(t2-t1),t1,t2,a,w))
    return best
print("  c      K   kappa_inf      Q          -log(Q)/c   3KQ         upper bound (t1,t2)")
for c in (3,5,7,9,11,15,21,31,51,101):
    k=kappa_inf(c); Q=-2.4*math.log1p(2*math.expm1(-k)); K=4*c*c; e=3*K*Q
    u=upper(c,e) if e<.1 and c<=31 else None
    print("%3d %6d   %.4e   %.4e   %.4f     %.1e   %s"%(c,K,k,Q,-math.log(Q)/c,e,"" if u is None else "%.3f  (%.2f, %.2f)"%u[:3]))
# 2. constants
k0=1/19; Q=2.4*k0
d=.502; s1=d/(1-d/9); assert s1<=.54                         # s <= .54 p for p <= 1/9
pm=2*k0*(1+(.54**2)*k0); assert pm<=1/9 and 2*(1+(.54**2)*k0)<=2.031
c1=.54*5/12; c2=.54*2.031*5/12; assert c1<=.2251 and c2<=.4571<=.46
u=.1
sg=math.expm1(c2*u)/u; sp=math.expm1(c1*u)/u                  # s^K <= sg*u resp. sp*u, with u = K Q^(2^i) <= 1/10
a=2*sg*(1+sg*u); b=2*sp*(1+sp*u); cc=(sp/(1-sp*u)+sg/(1-sg*u))/(1-Q)
print("Proposition 3: %.3f + %.3f + %.3f = %.3f <= 3"%(a,b,cc,a+b+cc)); assert a+b+cc<=3
# Proposition 9, four large directions, kappa <= 1/100
k=.01; ks=[k]
for _ in range(3): ks.append(2*ks[-1]+.58*ks[-1]**2)
assert ks[-1]<=1/9 and .58*ks[-1]**2<=40*k*k
S=sum(.5317*x/(1-.5317*x) for x in ks)/k; tot=S/(1-.4)
print("Proposition 9: costs",["%.4f"%x for x in ks]," next cost/kappa^2 <= %.1f, sum over scales %.1f kappa"%(.58*(ks[-1]/k)**2,tot))
print("PASS")

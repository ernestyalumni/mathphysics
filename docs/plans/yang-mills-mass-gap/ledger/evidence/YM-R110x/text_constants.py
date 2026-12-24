"""YM-R110x: the numerical constants used in the self-contained text (Sections 3 to 8).
Each line prints the computed value and the value used in the text; the script stops if a used value is too small."""
import math
def ck(name, val, used, up=True):
    ok = val <= used if up else val >= used
    print(f"{'ok ' if ok else 'BAD'} {name:<58} {val:.6f} {'<=' if up else '>='} {used}")
    assert ok, name
# Lemma 2
g = [i/1e5 for i in range(1, 11112)]
ck("Lemma 2: delta/p, p <= 1/9", max((1-math.sqrt(2*math.exp(-p)-1))/2/p for p in g), .502)
ck("Lemma 2: delta^2 e^p / p^2", .502**2*math.exp(1/9), .282)
ck("Lemma 2: p(2t)/p^2", max(-2*math.log(1-.282*p*p)/p/p for p in g), .58)
ck("Lemma 2: s/p = delta/(1-delta)/p", .502/(1-.502/9), .54)
# Proposition 3
ck("Prop 3: 2 + .58 kappa", 2+.58/19, 2.031)
ck("Prop 3: 2.031/19 against 1/9", 2.031/19, 1/9)
ck("Prop 3: .58*2.031^2", .58*2.031**2, 12/5)
ck("Prop 3, all circles: 2 + 2 (.54)^2 kappa", 2+2*.54**2/19, 2.031)
ck("Prop 3, all circles: .54*2.031*5/12", .54*2.031*5/12, 1)
ck("gap: -log(12/5*.007)/3", -math.log(12/5*.007)/3, 1.3, up=False)
# Lemma 7
e = .2; m = e*e/2
ck("Lemma 7: 4 + 1/(1-m)^2", 4+1/(1-m)**2, 5.05)
ck("Lemma 7: 5.05 e^2", 5.05*e*e, .21)
# Lemma 9, eta <= 1/2
eta = .5; c = math.sqrt(1-eta**2/4)
ck("Lemma 9: sqrt(3L)/L, L >= 2", math.sqrt(3/2), 1.23)
ck("Lemma 9: sqrt(3L+3L^2)/L, L >= 2", math.sqrt(4.5), 2.13)
ck("Lemma 9: |w3 x w4|", c, .96, up=False)
ck("Lemma 9: |Omega_3 - e1|/eta", math.sqrt(2*(1-c))/eta, .51)
a = .5/c
ck("Lemma 9: |w_mu x e1|/eta", a, .52)
ck("Lemma 9: |w_mu x e2|/eta", a+a*math.sqrt(1-c*c)/c, .67)
w = math.hypot(.52, .67)
ck("Lemma 9: |w_mu|/eta", w, .85)
ck("Lemma 9: |Omega_mu - s|/eta", math.sqrt(2*(1-math.sqrt(1-(.85*eta)**2)))/eta, .88)
ck("Lemma 9: class b, |w1||w2|", (.85*eta)**2, .19)
ck("Lemma 9: 2 (2.13+.88)^2", 2*(2.13+.88)**2, 32)
ck("coordinates: 2 arcsin(D/2)/D, D <= sqrt 2", 2*math.asin(math.sqrt(2)/2)/math.sqrt(2), 1.12)
# Proposition 10
ck("Prop 10: sqrt(32*36*108)", math.sqrt(32*36*108), 360)
ck("Prop 10: e + e(e-1)", math.e+math.e*(math.e-1), 8)
# size of b: 2x^2 = 9x + log(162e8), x = log log b
x = (9+math.sqrt(81+8*math.log(162e8)))/4
print(f"    size of b: log b = {math.exp(x):.1f}, b = 10^{math.exp(x)/math.log(10):.1f}")
for lam in (16, 32):                       # 162 P^4 log b = lambda' mu^2 with P = 100 ((log b)^2 + 1)
    lo, hi = 100., 1e5
    for _ in range(100):
        y = (lo+hi)/2
        if -math.log(lam)+2*math.log(y)**2 > math.log(162)+4*math.log(100*(y*y+1))+math.log(y): hi = y
        else: lo = y
    print(f"    size of b with lambda' = 1/{lam}: log b = {hi:.1f}, b = 10^{hi/math.log(10):.1f}")
# Lemma 11 and Section 8
s = 0.
for m2 in range(-60, 61):
    for m3 in range(-14, 15):
        for m4 in range(-14, 15):
            if m3 % 2 or m4 % 2:
                q = math.exp(-3*math.pi*math.sqrt(m2*m2/9+m3*m3+m4*m4))
                s += 2*(math.log1p(q)-math.log1p(-q))
print(f"    kappa_infinity = {s:.7f}, bound on kappa(e) = {-math.log(2*math.exp(-s)-1):.6f}")
ck("Section 8: bound on kappa(e)", -math.log(2*math.exp(-s)-1), .007)
q = math.exp(-math.pi)
print(f"    cost of the momentum (pi/3,0,0) without the twist = {2*math.log((1+q)/(1-q)):.4f}")
print("PASS")

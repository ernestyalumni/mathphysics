"""Independent directed rational comparisons for the theta certificate."""
from fractions import Fraction as F
from math import factorial
import json
from qwen_bounds import bounds, alpha, upper_sums

checks = []


def below(name, value, ceiling, strict=True):
    margin = ceiling - value
    passed = margin > 0 if strict else margin >= 0
    checks.append({"check": name, "value": str(value), "ceiling": str(ceiling),
                   "margin": str(margin), "pass": passed})


def interval_check(name, lo, hi, lower, upper):
    if lower is not None:
        below(name + "-lower", lower, lo)
    below(name + "-upper", hi, upper)


wlo, whi = F("1.427"), F("1.428")
x = F(11949, 10000)
below("wlo", wlo, x*x)
below("whi", x*x, whi)
for n, low, high in [(0, F("1.9"), F("1.907")),
                     (1, F("1.567"), F("1.575")),
                     (2, None, F("1.42")),
                     (3, None, F("1.33"))]:
    interval_check(f"H{n}", bounds(n,wlo,4)[0], bounds(n,whi,4)[1], low, high)

# Check each individual hand-rounding in the note, including the tighter
# successor ratio for the k>=5 remainder.
hand = {
    0: ("0.714","0.170","0.02023","0.001445","0.000073"),
    1: ("0.476","0.085","0.0081","0.000485","0.000021"),
    2: ("0.357","0.051","0.00405","0.000207","0.000009"),
    3: ("0.2856","0.034","0.00232","0.000104","0.000004"),
}
for n, limits in hand.items():
    term = F(1)
    for k, limit in enumerate(limits, 1):
        term *= whi / (k * (n+k+1))
        value = term if k < 5 else term / (1 - whi/(6*(n+7)))
        below(f"H{n}-term-{k}", value, F(limit), strict=False)
    below(f"H{n}-hand-total", 1 + sum(map(F,limits)),
          F(("1.907","1.575","1.42","1.33")[n]))
for n, limits in [(0,("0.7135","0.1696","0.0201")),
                  (1,("0.4756","0.0848","0.0080"))]:
    term = F(1)
    for k, limit in enumerate(limits,1):
        term *= wlo / (k * (n+k+1))
        below(f"H{n}-lower-term-{k}", F(limit), term, strict=False)
for n, low, high in [(1,F(".49"),F(".5")),(2,None,F(".18")),(3,None,F(".05"))]:
    lo,hi = alpha(n,x,48)
    interval_check(f"alpha{n}",lo,hi,low,high)
below("n4-factorial-ceiling", F(6,5)**4/factorial(5), F(".018"))
A,B,G = upper_sums()
for n, value, ceiling in [("A",A,F(".01")),("B",B,F(".019")),("G",G,F("2.86"))]:
    below(n,value,ceiling)
# Use the quoted coarser targets as a second check on the final inequalities.
A0,B0,G0 = F(".01"),F(".019"),F("2.86")
below("var-fundamental",1+3*F(".18")-4*F(".49")**2,F(".77")**2)
below("axis-squared",2*(2*F(".5")**4*F(".77")+A0)**2,F(".151")**2)
below("rectangle",3*F(".18")**2,4*F(".49")**4)
below("mixed-fundamental",2*F(".5")**6+12*F(".5")**6*F(".18"),F(".065"),False)
below("mixed-upper",G0*(2*(2*F(".5")**3)*B0+B0**2),F(".029"))
below("mean-axis",2*(4*F(".5")**5+F(".18")*A0),F(".2536"),False)
below("mean-mixed1",(2*F(".5")**4)**2*(1+3*F(".18")),F(".0241"))
below("mean-mixed-other",G0*(F(".25")*A0/3+(A0/3)**2),F(".0025"))
E=F(".1162")
below("row-ratio",(F(".245")/F(".719"))**2,E)
v=F(".54")
base=v*(1-E)-E
below("radical-base",F(0),base)
below("radical-square",E*(1+E),base**2)
below("q-threshold",v*v/(1-v*v),F(".42"))
print(json.dumps({"checks":checks,"valid":all(c["pass"] for c in checks)},indent=2))

"""YM-R110xs: the numbers of the note, from the definitions in YM/RG/History.lean of the November source.

threshold(b) = b^(-1/2) exp((log log b)^2)        (Calendar.threshold, lines 70-74)
smallField: threshold <= 1 at every level          (Fits, line 99)
sizeT: side >= 100 (ceil((log b)^2) + 1)           (line 100)
logCost: log(1 + paths + 1/width + columns + relaxation + supportExponent) / log(block) <= 1/J^2   (lines 106-109)
"""
import math


def thr(b):
    return b ** -0.5 * math.exp(math.log(math.log(b)) ** 2)


def root(lo, hi):
    for _ in range(200):
        mid = math.sqrt(lo * hi)
        if (thr(lo) > 1) == (thr(mid) > 1):
            lo = mid
        else:
            hi = mid
    return lo


r1, r2 = root(20, 200), root(1e5, 1e7)
top = max(thr(10 ** (x / 100)) for x in range(200, 600))
print(f"threshold <= 1 exactly for bar <= {r1:.1f} and for bar >= {r2:.4g}; its largest value in between is {top:.3f}")
print()
print("bar        cover  smallest period  monitor     threshold  allowance  forced allowance  V*forced (V = period^4)")
for b in (r2, 1e6, 1e8, 1e12, 1e24, 1e32, 1e40):
    L = math.log(b)
    cov = math.ceil(L * L)
    P = 100 * (cov + 1)
    mon = math.exp(math.log(L) ** 2)
    w = math.exp(-mon ** 0.2)
    print(f"{b:9.3g}  {cov:5d}  {P:15d}  {mon:10.4g}  {thr(b):9.3f}  {b ** -1.1:9.2e}  {w:16.3e}  {P ** 4 * w:10.2e}")
print()
print(f"blocks, from logCost and columns >= 1: log L >= J^2 log 2; for J = 4 this is L >= {2 ** 16} (odd, so 65537)")
e = 16 * math.log(106)
print(f"constructed histories, support exponent 104 at the first stage: log L_0 >= 16 log 106 = {e:.2f}, L_0 >= {math.exp(e):.3g}")
print()
for K, name in ((1, "SU(2)"), (16, "16 copies"), (36, "36 copies")):
    s = K * 11 / (3 * math.pi ** 2)
    print(f"{name:10s} slope {s:7.3f}; smallest step of the coupling {(s - 1 / 16) * 16 * math.log(2):6.1f}; "
          f"first step of a constructed history {(s - 1 / 16) * e:5.0f}; coupling per copy at the smallest bar {r2 / K:9.3g}")

"""Audit the archived D2 table and compare independently acquired fixtures."""
from decimal import Decimal as D
from pathlib import Path
import itertools
import math
import re
import sys

primary_dir = Path(sys.argv[1])
review_dir = Path(sys.argv[2])

primary = {}
for name in ("grid", "ext", "e2", "e3"):
    for line in (primary_dir / f"{name}-output.txt").read_text().splitlines():
        fields = line.split("\t")
        if fields[0] != "CASE":
            continue
        _, kind, n, h, c, ml, size, g_lo, g_hi, d_lo, d_hi, width, flag, *_ = fields
        key = kind, int(n), int(h), int(ml)
        assert key not in primary
        if flag == "MEMORY-LIMIT":
            primary[key] = None
            continue
        bounds = tuple(map(D, (g_lo, g_hi, d_lo, d_hi)))
        assert bounds[0] <= bounds[1] and bounds[2] <= bounds[3]
        assert abs(bounds[0]+bounds[3]-1) <= D("2e-12")
        assert abs(bounds[1]+bounds[2]-1) <= D("2e-12")
        assert abs(bounds[1]-bounds[0]-D(width)) <= D("0.006")*D(width)+D("2e-12")
        expected_size = ((4*int(n)+int(h))**4 if kind == "C4"
                         else 2*(int(n)+int(h))**4 - int(h)**int(c)*(int(n)+int(h))**(4-int(c)))
        assert int(size) == expected_size
        primary[key] = bounds

independent = {}
for name in ("controls", "half", "wide", "extension", "e3_fallback", "cube2", "cube4"):
    count, overlap, max_discrepancy, max_width = 0, 0, D(0), D(0)
    for line in (review_dir / f"{name}.txt").read_text().splitlines():
        pair = re.match(r"PAIR d=4 n=(\d+) h=(\d+) c=(\d+) ml=(\d+) delta=\[([^,]+),([^\]]+)\]", line)
        cube = re.match(r"CUBE blocks=4 n=(\d+) h=(\d+) ml=(\d+) g=(\S+)", line)
        if pair:
            n, h, cls, ml, lo, hi = pair.groups()
            key = "P"+cls, int(n), int(h), int(ml)
            interval = tuple(map(D, (lo, hi)))
            if interval[1]-interval[0] > D("1e-7"):
                print("WIDTH-FAIL", key, interval)
                continue
            actual = primary[key][2:]
        elif cube:
            n, h, ml, point = cube.groups()
            key = "C4", int(n), int(h), int(ml)
            interval = (D(point), D(point))
            actual = primary[key][:2]
        else:
            continue
        independent[key] = interval
        estimate = sum(interval)/2
        discrepancy = max(D(0), actual[0]-estimate, estimate-actual[1])
        assert discrepancy <= D("5e-8"), (key, interval, actual)
        overlap += (interval[0] <= actual[1] and interval[1] >= actual[0])
        count += 1
        max_discrepancy = max(max_discrepancy, discrepancy)
        max_width = max(max_width, interval[1]-interval[0])
        print("COMPARE", key, f"ind={interval[0]}..{interval[1]} primary={actual[0]}..{actual[1]} distance={discrepancy}")
    print(f"SUMMARY {name}: compared={count} overlap={overlap} max_distance={max_discrepancy:.4g} max_width={max_width:.4g}")

def ratios(data, kind, hs, ml):
    series = [data[kind, n, h, ml] for n, h in zip((4,6,8), hs)]
    return [(right[0]/left[1], right[1]/left[0]) for left, right in zip(series, series[1:])]

primary_delta = {k:v[2:] for k,v in primary.items() if v and k[0].startswith("P")}
ind_delta = {k:v for k,v in independent.items() if k[0].startswith("P")}
verdicts = {}
for label, variants in [("1/2", [(2,3,4)]), ("3/4", [(3,4,6), (3,5,6)])]:
    for ml in (4,8,16):
        per_variant = []
        for hs in variants:
            rr = [ratios(primary_delta, kind, hs, ml) for kind in ("P3","P4")]
            convergent = all(lo >= D(".9") and hi <= D("1.15") for r in rr for lo,hi in r)
            growing = any(all(lo >= D("1.3") for lo,hi in r) for r in rr)
            per_variant.append((convergent, growing))
            if label == "1/2" or ml == 4:
                independent_rr = [ratios(ind_delta, kind, hs, ml) for kind in ("P3","P4")]
                assert all(abs((a+b-c-d)/2) < D("1e-6")
                           for r,s in zip(rr,independent_rr) for (a,b),(c,d) in zip(r,s))
            print("RATIOS", label, hs, ml, [[round((lo+hi)/2,6) for lo,hi in r] for r in rr])
        verdict = ("CONVERGENT" if all(v[0] for v in per_variant)
                   else "GROWING" if all(v[1] for v in per_variant) else "mixed")
        verdicts[label,ml] = verdict
        print("CELL", label, ml, verdict)

global_verdict = ("CONVERGENCE" if any(all(verdicts[label,ml] == "CONVERGENT" for ml in (4,8,16)) for label in ("1/2","3/4"))
                  else "DEGENERATION" if all(v == "GROWING" for v in verdicts.values()) else "UNRESOLVED")
assert global_verdict == "UNRESOLVED"
print("GLOBAL", global_verdict)

def criterion(d3, d4, cube=None):
    cap = D(6)/D(7) - 16*d3[0] - 6*d4[0]
    req = D(7)/D(16) + D(21)/D(2)*d3[1] + D(63)/D(16)*d4[1]
    if cube is None:
        return cap, req
    lam_lo = D(32)/D(21)*cube[0]-D(2)/D(3)-16*d3[1]-6*d4[1]
    lam_hi = D(32)/D(21)*cube[1]-D(2)/D(3)-16*d3[0]-6*d4[0]
    return cap, req, lam_lo, lam_hi

rows = {}
table_text = (primary_dir / "decide-all-output.txt").read_text()
for line in table_text.splitlines():
    m = re.match(r"  n=(\d+) h=(\d+) ml=(\d+).*required g4 > (\S+) \(certified\), Lambda_cap ([-.\d]+)(.*)", line)
    if m:
        n,h,ml,req,cap,tail = m.groups()
        key = tuple(map(int, (n,h,ml)))
        pair = [D(cap),D(req)]
        lam = re.search(r"Lambda_lb ([-.\d]+) Lambda_ub ([-.\d]+)", tail)
        if lam:
            pair.extend(map(D, lam.groups()))
        rows[key] = pair

checked = 0
for kind,n,h,ml in primary_delta:
    if kind != "P3" or ("P4",n,h,ml) not in primary_delta:
        continue
    c = primary.get(("C4",n,h,ml))
    expected = criterion(primary_delta[kind,n,h,ml], primary_delta["P4",n,h,ml], c[:2] if c else None)
    actual = rows[n,h,ml]
    assert len(actual) == len(expected)
    assert all(abs(x-y) <= D("0.0000500001") for x,y in zip(actual, expected)), ((n,h,ml),actual,expected)
    checked += 1
assert checked == len(rows)
print("ALL PRIMARY ROWS",len(primary),"finite",sum(x is not None for x in primary.values()),"Lambda rows",checked)

for n, h, ml in ((2,1,4),(4,2,8),(10,5,16),(12,6,16),(14,7,16),(14,7,32),(14,7,64)):
    values = criterion(ind_delta["P3",n,h,ml], ind_delta["P4",n,h,ml], independent.get(("C4",n,h,ml)))
    print("INDEPENDENT CRITERION",n,h,ml,*[f"{v:.10f}" for v in values])

# Independently evaluate the log slopes and OLS fit residuals from archive midpoints.
for kind, ml in itertools.product(("P3","P4"), (0,4,8,16)):
    ns = [4,6,8,10,12,14]
    ys = [float(sum(primary_delta[kind,n,n//2,ml])/2) for n in ns]
    slopes = [(b-a)/math.log(m/n) for a,b,n,m in zip(ys,ys[1:],ns,ns[1:])]
    print("SLOPES",kind,ml,[round(x,4) for x in slopes])
    for label,xs in (("log",[math.log(n) for n in ns]),("1/n",[1/n for n in ns]),("1/n²",[1/n**2 for n in ns])):
        mx, my = sum(xs[3:])/3, sum(ys[3:])/3
        beta = sum((x-mx)*(y-my) for x,y in zip(xs[3:],ys[3:]))/sum((x-mx)**2 for x in xs[3:])
        alpha = my-beta*mx
        print("FIT",kind,ml,label, [round(alpha+beta*x-y,5) for x,y in zip(xs[:3],ys[:3])])

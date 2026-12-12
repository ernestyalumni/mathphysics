"""Compare the two sealed N21 reductions. No samples or simulation needed."""
from hashlib import sha256
from pathlib import Path
from math import isfinite, hypot, exp, log
import re
import sys


if not __debug__:
    raise SystemExit("Run with assertions enabled")
producer, reviewer = map(Path, sys.argv[1:])
digests = {
    "pilot-n6.txt": "06cc7e4fe817464d9a4009c602dff04e9ed7ed89e458543c31b5b63aa88582d9",
    "haar-n6.txt": "3967e232a6e1b74388c6f418e3264385ee07ff92b6d14bca1e40ec832dd152b5",
    "held-n6.txt": "d3c95ce09c483c4520739a3f538cc2c120907bfa03304fbb873a786dab53ee31",
    "starts-n6.txt": "a679d1392f538a81fdc76000d787b5c01b1619fa1a7fc47b82dff76ab1e37b16",
    "raw-n6.sha256": "d83ad02dac158ffc7af133896d5b1e172f69d02971923d4db79ccd84daf6a87d",
    "independent.txt": "b3540db16135963078377446a4e1adec312d851bf31be965a49175c01d71df92"
}
reports = {}
for name, digest in digests.items():
    data = ((reviewer if name == "independent.txt" else producer) / name).read_bytes()
    assert sha256(data).hexdigest() == digest, name
    reports[name] = data.decode().splitlines()

R = reports["independent.txt"]
P = reports["pilot-n6.txt"]
H = reports["haar-n6.txt"]
T = reports["held-n6.txt"]
G = reports["starts-n6.txt"]
errors = {}


def line(rows, prefix):
    hit, = [s.strip() for s in rows if s.strip().startswith(prefix)]
    return hit


def check(key, a, b):
    assert key not in errors
    err = abs(float(a) - float(b))
    assert isfinite(err) and err <= 1e-10, (key, a, b)
    errors[key] = err


def val(text, name):
    return float(re.search(r"\b" + name + r"=(-?[\d.e+-]+)", text)[1])


def status(rows, prefix):
    assert ": PASS" in line(rows, prefix)


names = {"time": "abs_temporal_line", "block": "mean_block",
         "spatial": "mean_abs_spatial_winding"}
assert len(P) == 34 and len(H) == 9 and len(T) == 19 and len(G) == 6
for p in P[:32]:
    i = int(val(p, "pair"))
    tag = p.split("series=")[1].split()[0]
    if "-" in tag:
        base, letter = tag.split("-")
        label = f"chain {2*i + 'AB'.index(letter):02} {names[base]}"
    else:
        label = f"pair {i} W_{tag}"
    row = line(R, f"tau[{label}]")
    check("tau " + label, val(p, "tau"), row.split(' = ')[1].split()[0])
    assert "constant=false capped=false" in p and "constant=false censored=false" in row
    # First and last member of the SAME nonpositive lag pair.
    odd, even = val(row, "stop_lag"), val(p, "lag")
    assert odd % 2 == 1 and odd + 1 == even and 2 <= even < 128
assert P[-2:] == ["WARM 4096 DRAWS 1024 STRIDE 8", "ELIGIBLE block=32"]
assert "B = 32" in line(R, "max tau") and line(R, "PILOT DECISION:") == "PILOT DECISION: PROCEED"
check("pilot max", max(val(p, "tau") for p in P[:32]), line(R, "max tau").split()[3].strip(","))
assert H[0] == "N21 Haar n=6 pairs=8 draws=256 block=8"
assert T[0] == "N21 held-out n=6 pairs=128 draws=1024 block=32"
haar = R[R.index(line(R, "== Stage 4")):R.index(line(R, "== Stage 5"))]
product = R[R.index(line(R, "== Stage 5")):R.index(" -- held-out pairs --")]
held = R[R.index(" -- held-out pairs --"):]


def table(report, prefix, rows, score, units, draws, block):
    p = line(report, prefix + " mean=")
    w = line(rows, score + ":")
    mean, se = val(w, "mean"), val(w, "max")
    assert tuple(map(int, re.findall(r"\(n=(\d+)\)", w))) == (units, units*draws//block, units*draws//(2*block))
    x = [val(w, "SE_units"), val(w, f"SE_batch{block}"), val(w, f"SE_batch{2*block}")]
    assert se == max(x)
    for label, v in zip("mean se pair batch double low high".split(),
                        [mean, se, *x, mean-3.8*se, mean+3.8*se], strict=True):
        check(prefix + " " + label, val(p, label), v)
    return mean, se


for title, pr, rows, units, draws, block in [
        ("HAAR", H, haar, 8, 256, 8), ("PRODUCT", T, product, 64, 1024, 32)]:
    for score in ("joint", "winding"):
        w, sw = table(pr, f"{title} {score} W", rows, "W_"+score, units, draws, block)
        y, sy = table(pr, f"{title} {score} S", rows, "S_"+score, units, draws, block)
        assert w+3.8*sw >= 1 and abs(y) <= max(0.008, 3.8*sy)
        assert f"{title} {score} pass=true" in pr
        for suffix in ["|S|", "W+3.8SE"]:
            status(rows, f"GATE {title.capitalize() if title == 'HAAR' else 'product'} {score} {suffix}")
    h = line(pr, title + " mismatch_prevalence")
    hv = val(line(rows, "H prevalence (H12+H21)"), "mean")
    check(title+" H", val(h, "mismatch_prevalence"), hv)
    assert 0.30 <= hv <= 0.70 and h.endswith("pass=true")
    status(rows, "GATE " + ("Haar" if title == "HAAR" else "product") + " H prevalence")
assert H[-1] == "HAAR PASS"
mean, se = table(T, "JOINT", held, "W_joint", 128, 1024, 32)
table(T, "WINDING", held, "W_winding", 128, 1024, 32)
table(T, "PAIRED DIFFERENCE", held, "W_joint-W_winding (paired)", 128, 1024, 32)

for label, tag, floor in [("joint", "W_joint", .008), ("winding", "W_winding", .008),
                          ("block", "mean_block", .002), ("abs-temp", "abs_temporal_line", .015),
                          ("abs-space-over-vs", "normalized_mean_abs_spatial_winding", .05)]:
    a, b = line(T, "START " + label), line(G, "GROUP " + label)
    w = line(held, "GATE hot/cold " + tag)
    assert a.endswith("pass=true") and ": PASS" in w and val(b, "floor") == floor
    assert w.count("(n=64)") == 2 and val(b, "hot_count") == val(b, "cold_count") == 64
    h, c = w.split("hot mean=")[1].split(" cold mean=")
    for key, part in zip(("hot", "cold"), (h, c)):
        check(label+" "+key, val(a, key), part.split()[0])
        check(label+" "+key+" se", val(b, key+"_pair_se"), val(part, "SE"))
    check(label+" abs", val(a, "diff"), abs(val(w, "diff")))
    check(label+" limit", val(a, "limit"), val(w, "bound"))
    bound = max(floor, 3.8*hypot(val(h, "SE"), val(c, "SE")))
    assert abs(val(w, "diff")) <= bound and abs(val(w, "bound")-bound) < 1e-15
assert "GATES haar=true precision=true all=true" in T and 0 < 3.8*se <= .006
assert "true | eligible: true" in line(held, "all gates")
low, high = mean-3.8*se, mean+3.8*se
for key, target in zip(["mean", "se", "low", "high"], [mean, se, low, high]):
    check("detail "+key, val(G[-1], key), target)
for side, x in zip(["L", "U"], line(held, "interval [").split("= [")[1][:-1].split(", ")):
    check("interval "+side, val(G[-1], {"L":"low", "U":"high"}[side]), x)
for k, name in [(45, "PRIMARY"), (80, "DESCRIPTIVE")]:
    a, w = line(T, f"{name} 1/{k}"), line(held, f"d=1/{k} ")
    check(name+" threshold", val(a, "line"), w.split("exp(-d)=")[1].split()[0])
    assert high < exp(-1/k) and a.endswith(" EXCLUDES") and w.endswith("CLASSIFICATION=EXCLUDES")
check("lower estimate", -log(high), line(held, "lower estimate").split()[-1])
worst = max(errors, key=errors.get)
print("PASS 32 tau and lag pairs, B=32, 8 Haar pairs, 64 product groups, 128 held pairs")
print("PASS 11 complete statistic rows, 5 hot/cold splits, all gates, EXCLUDES at both lines")
print(f"PASS {len(errors)} real comparisons, largest absolute difference {errors[worst]:.12g} at {worst}")

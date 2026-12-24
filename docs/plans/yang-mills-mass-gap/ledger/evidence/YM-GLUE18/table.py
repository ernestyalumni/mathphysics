# YM-GLUE18: S_n, n S_n and the total response rho = S_n * links / boundary links, from the run files. Usage: table.py <folder>
import glob, re, sys
R = {}
for f in glob.glob(sys.argv[1] + "/run*.txt"):
    t = open(f).read().strip().splitlines()[-1]
    h = re.search(r"layer beta (\S+) L (\d+) side (\d+) boundary (\S+) histories (\d+) links (\d+) boundary links (\d+)", t)
    v = [(float(a), float(b)) for a, b in re.findall(r"(\d+\.\d{4})\((\d+\.\d{4})\)", t)]
    R[(float(h[1]), h[4], int(h[3]))] = (v, int(h[6]), int(h[7]))
for beta, y in sorted({k[:2] for k in R}):
    ns = sorted(k[2] for k in R if k[:2] == (beta, y))
    print(f"beta {beta} boundary {y}: " + "; ".join(f"n={n} S={R[beta,y,n][0][0][0]:.3f}({1000*R[beta,y,n][0][0][1]:.0f}) nS={n*R[beta,y,n][0][0][0]:.1f} rho={R[beta,y,n][0][0][0]*R[beta,y,n][1]/R[beta,y,n][2]:.2f}" for n in ns))
for y in ("thermal", "along", "against"):
    v = [a for a, _ in R[2.3898, y, 14][0]]
    print(f"factor per layer at n=14, {y}: " + " ".join(f"{a/b:.2f}" for a, b in zip(v, v[1:])))

"""L3d. Kimi K3.1 Pro via Pi, independent margin check."""
import sys

if len(sys.argv) != 4:
    raise SystemExit(1)


def require(condition):
    if not condition:
        raise ValueError("invalid input")


groups = {}
with open(sys.argv[1], encoding="utf-8") as f:
    for line in f:
        if not line.strip():
            continue
        row = tuple(map(int, line.split()))
        require(len(row) == 9)
        t, d, J, k, n, maximum, B, T, C = row
        require(0 <= t <= 2 and 0 <= k <= 4 and C == B + T)
        groups.setdefault((t, d, J), []).append(row)

require(len(groups) == 8)
selected = {}
for key, rows in groups.items():
    require(len(rows) == 5)
    require({r[3] for r in rows} == set(range(5)))
    require(len({(r[4], r[5], r[7]) for r in rows}) == 1)
    selected[key] = min(rows, key=lambda r: (r[8], r[3]))

old = {}
with open(sys.argv[2], encoding="utf-8") as f:
    for line in f:
        if not line.strip():
            continue
        o = tuple(map(int, line.split()))
        require(len(o) == 19)
        old[o[:3]] = o

vacuum = {}
with open(sys.argv[3], encoding="utf-8") as f:
    for line in f:
        fields = line.split()
        if not fields or fields[0] == "V":
            continue
        if fields[0] == "B":
            require(len(fields) >= 6)
            code = int(fields[1])
            V = max(int(fields[4]), int(fields[5]))
            require(V > 0)
            vacuum[code] = V

SCALE = 10**15
LIMIT = 10**30
output = []

for t, d, J in sorted(selected):
    _, _, _, k, n, maximum, B, T, C = selected[(t, d, J)]
    code = [5, 8, 9][t]
    o = old[(code, d, J)]
    V = vacuum[code]

    oldD = o[5]
    E = min(C, oldD)
    base = o[4] + o[6] + o[11]
    numerator = (base + E) * SCALE
    margin = V - numerator

    scaled = LIMIT * numerator
    upper = min(LIMIT, -((-scaled) // V))
    path_reduction_needed = max(0, (-margin) // SCALE + 1)

    output.append(" ".join(map(str, (
        t, d, J, k, n, maximum, B, T, C,
        oldD, E, base, V, margin, upper, path_reduction_needed
    ))))

sys.stdout.write("\n".join(output) + "\n")

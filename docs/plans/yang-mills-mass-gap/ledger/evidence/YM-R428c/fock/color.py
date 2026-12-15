# Local Qwen. Imported without editing either function. See individual.py.
import math
from collections import defaultdict

def add_species(dp, choices):
    out = defaultdict(int)
    for (key, j), count in dp.items():
        for n, incr in choices:
            new_key = tuple(a + b for a, b in zip(key, incr))
            for a in range(n, -1, -2):
                for J in range(abs(j - a), j + a + 1):
                    out[(new_key, J)] += count
    return dict(out)

def angular(u, counts):
    qs = [math.exp(-math.pi * u * math.sqrt(s)) for s in counts]
    qs = [q for q in qs if q >= 1e-22]
    C = -sum(counts[s] * math.log(1 - q) for s, q in zip(counts, qs))
    out = []
    for j in range(512):
        x = math.cos(math.pi * (j + 0.5) / 512.0)
        inner = C - sum(counts[s] * math.log1p(-2 * q * x + q * q) for s, q in zip(counts, qs))
        out.append((1 - x) * math.exp(inner))
    return (math.fsum(out) / 512.0, 3 * C)

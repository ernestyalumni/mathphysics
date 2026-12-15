"""Independent layout, enumeration by single species and direct spin sums."""
import math
from collections import Counter
from functools import lru_cache
from color import add_species, angular


@lru_cache(None)
def counts():
    out = Counter()
    for a in range(61):
        for b in range(a, 61):
            for c in range(max(1, b), 61):
                if b == 0:
                    continue
                perms = 1 if a == c else (3 if a == b or b == c else 6)
                out[a*a+b*b+c*c] += perms*(1 + (a != 0))
    return out


def logtraces(u):
    # The independent kernel filters the q list before pairing with keys.
    # Sorted squared radii ensure this removes only the trailing suffix.
    # It reports the angular average itself, before the logarithm.
    integral, raw = angular(u, dict(sorted(counts().items())))
    return math.log(integral), raw


def factor(s):
    mult = 1
    i = 2
    while i*i <= s:
        while s % (i*i) == 0:
            s //= i*i
            mult *= i
        i += 1
    return s, mult


def levels():
    available = sorted((s for s in counts() if s <= 64), reverse=True)
    radicals = sorted({factor(s)[0] for s in available})
    roots = [math.sqrt(d) for d in radicals]

    @lru_cache(None)
    def energy(key):
        return math.fsum(c*v for c, v in zip(key, roots) if c)

    dp = {((0,)*len(roots), 0): 1}
    for s in available:
        d, mult = factor(s)
        choices = [(n, tuple(n*mult if h == d else 0 for h in radicals))
                   for n in range(math.isqrt(64//s)+1)]
        for copy in range(counts()[s]):
            # States too full to accept a quantum still have n=0.
            active, frozen = {}, {}
            for state, count in dp.items():
                dst = active if energy(state[0])+math.sqrt(s) <= 8+1e-10 else frozen
                dst[state] = count
            for state, count in add_species(active, choices).items():
                if energy(state[0]) <= 8+1e-10:
                    frozen[state] = frozen.get(state, 0)+count
            dp = frozen
    return {tuple((d, c) for d, c in zip(radicals, key) if c): mult
            for (key, j), mult in dp.items() if j == 0 and mult > 0}

from functools import lru_cache
from collections import Counter
from typing import Tuple

@lru_cache(maxsize=None)
def singlets(ns: Tuple[int, ...]) -> int:
    """Compute multiplicity of spin-zero in tensor product of spins.

    Uses weight convolution: start with {0:1}, for each spin n,
    convolve with weights n, n-2, ..., -n. Result is total weight-0
    minus total weight-2 multiplicity.
    """
    if not ns:
        return 1

    weights = Counter({0: 1})

    for n in ns:
        new_weights = Counter()
        for w, count in weights.items():
            for k in range(n, -n - 2, -2):
                new_weights[w + k] += count
        weights = new_weights

    return weights[0] - weights[2]

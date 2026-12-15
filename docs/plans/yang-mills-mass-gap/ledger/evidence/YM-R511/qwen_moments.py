import math
from typing import Tuple

def moment_row(outer: list[float], left: list[float], right: list[float]) -> Tuple[float, ...]:
    """
    Compute moment statistics for three lists of 16 finite floats.

    Each index i is part of a time pair (i xor 1).

    Returns a tuple with:
        - mean of outer
        - mean of left
        - mean of right
        - For lag 0 (j = i):
            - outer pair product mean
            - inner A pair product mean
            - inner B pair product mean
            - cross product mean
            - within difference product mean
        - For lag 2 (j = i xor 1):
            - outer pair product mean
            - inner A pair product mean
            - inner B pair product mean
            - cross product mean
            - within difference product mean
    """
    n = 16
    assert len(outer) == n and len(left) == n and len(right) == n

    # Compute means
    mean_outer = math.fsum(outer) / n
    mean_left = math.fsum(left) / n
    mean_right = math.fsum(right) / n

    # Lag 0: j = i
    lag0_outer = math.fsum(outer[i] * outer[i] for i in range(n)) / n
    lag0_inner_a = math.fsum(left[i] * left[i] for i in range(n)) / n
    lag0_inner_b = math.fsum(right[i] * right[i] for i in range(n)) / n
    lag0_cross = math.fsum(left[i] * right[i] for i in range(n)) / n
    lag0_within = math.fsum((left[i] - right[i]) * (left[i] - right[i]) for i in range(n)) / (2 * n)

    # Lag 2: j = i xor 1
    lag2_outer = math.fsum(outer[i] * outer[i ^ 1] for i in range(n)) / n
    lag2_inner_a = math.fsum(left[i] * left[i ^ 1] for i in range(n)) / n
    lag2_inner_b = math.fsum(right[i] * right[i ^ 1] for i in range(n)) / n
    lag2_cross = math.fsum(left[i] * right[i ^ 1] + right[i] * left[i ^ 1] for i in range(n)) / (2 * n)
    lag2_within = math.fsum((left[i] - right[i]) * (left[i ^ 1] - right[i ^ 1]) for i in range(n)) / (2 * n)

    return (mean_outer, mean_left, mean_right,
            lag0_outer, lag0_inner_a, lag0_inner_b, lag0_cross, lag0_within,
            lag2_outer, lag2_inner_a, lag2_inner_b, lag2_cross, lag2_within)

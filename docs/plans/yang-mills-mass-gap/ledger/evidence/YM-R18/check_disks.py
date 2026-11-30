"""Compare the punctured torus edge density with direct finite group integration."""
from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
from importlib.util import module_from_spec, spec_from_file_location
from itertools import product
from math import prod
from pathlib import Path

path = Path(__file__).resolve().parents[1] / "YM-R13/check_quaternion.py"
spec = spec_from_file_location("quaternion", path)
quaternion = module_from_spec(spec)
spec.loader.exec_module(quaternion)
mul, inv = quaternion.mul, quaternion.inverse
group = tuple(range(8))
weight = tuple(4 if u == 0 else 1 if u == 4 else 2 for u in group)
characters = [
    tuple((-1) ** ((mask & (u % 4)).bit_count()) for u in group)
    for mask in range(4)
] + [tuple(2 * (1 - quaternion.energy(u)) for u in group)]
dimensions = [row[0] for row in characters]
coefficients = [
    Q(sum(w * x for w, x in zip(weight, row)), len(group) * row[0])
    for row in characters
]
leading = coefficients[0]
ratio = [x / leading for x in coefficients]


def multiply_counts(left, right):
    counts = Counter()
    for u, count_u in left.items():
        for v, count_v in right.items():
            counts[mul(u, v)] += count_u * count_v
    return counts


handles = Counter(mul(mul(x, y), mul(inv(x), inv(y))) for x, y in product(group, repeat=2))
conjugates = [Counter(mul(mul(g, u), inv(g)) for g in group) for u in group]


@lru_cache(None)
def face_convolution(area):
    """Normalized Haar convolution of the original rational one-face weight."""
    if area == 1:
        return weight
    previous = face_convolution(area - 1)
    return tuple(sum(Q(weight[g], 8) * previous[mul(inv(g), h)] for g in group) for h in group)


def check(areas):
    complement = 3
    total_area = sum(areas) + complement
    partition = sum(x ** total_area for x in ratio)
    variation = Q(0)
    normalization = Q(0)
    for boundaries in product(group, repeat=len(areas)):
        counts = handles
        for boundary in boundaries:
            counts = multiply_counts(counts, conjugates[boundary])
        kernel = face_convolution(complement)
        direct = sum(count * kernel[inv(u)] for u, count in counts.items()) / sum(counts.values())
        density = direct / (leading ** complement * partition)
        expression = sum(
            r ** complement * prod(Q(row[u], dim) for u in boundaries)
            for r, row, dim in zip(ratio, characters, dimensions)
        ) / partition
        assert density == expression
        probability = prod(
            face_convolution(area)[u] / (8 * leading ** area)
            for area, u in zip(areas, boundaries)
        )
        normalization += probability * density
        variation += probability * abs(density - 1) / 2
    bound = (sum(x ** complement for x in ratio[1:]) + partition - 1) / (2 * partition)
    assert normalization == 1 and variation <= bound
    return variation, bound


if __name__ == "__main__":
    print("holes\tassignments\tTV_exact\tTV_bound")
    for holes in (1, 2, 3):
        tv, upper = check((1, 2, 1)[:holes])
        print(holes, 8 ** holes, tv, upper, sep="\t")

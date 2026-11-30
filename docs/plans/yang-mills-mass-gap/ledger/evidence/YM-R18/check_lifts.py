"""Compare direct periodic placement counts per translate with infinite-grid lifts."""
from functools import lru_cache
from itertools import product
from math import prod


def marked(sites, widths):
    return {x + offset for x, width in zip(sites, widths) for offset in range(-1, width + 2)}


def one_run_on_circle(sites, widths, length):
    marks = {v % length for v in marked(sites, widths)}
    return sum((v - 1) % length not in marks for v in marks) == 1


@lru_cache(None)
def compare(widths):
    k = len(widths)
    span = 4 * k
    expected = set()
    for rest in product(range(-span, span + 1), repeat=k - 1):
        sites = (0,) + rest
        marks = marked(sites, widths)
        if max(marks) - min(marks) + 1 == len(marks):
            expected.add(rest)

    for length in (53, 106):
        actual = set()
        for rest in product(range(length), repeat=k - 1):
            sites = (0,) + rest
            if one_run_on_circle(sites, widths, length):
                lifted = tuple((x + length // 2) % length - length // 2 for x in rest)
                assert one_run_on_circle(tuple(x - 1 for x in sites), widths, length)
                actual.add(lifted)
        assert actual == expected
    return len(expected)


if __name__ == "__main__":
    # A point, both axis-aligned edges, or a face in the two retained coordinates.
    footprints = tuple(product((0, 1), repeat=2))
    print("order\tordered_single_box_patterns_per_origin")
    for k in (1, 2, 3):
        total = 0
        for choices in product(footprints, repeat=k):
            total += prod(compare(tuple(widths)) for widths in zip(*choices))
        print(k, total, sep="\t")

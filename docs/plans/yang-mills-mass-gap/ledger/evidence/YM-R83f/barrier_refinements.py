"""Exact geometric and trigonometric enclosures for the R59 trial comparisons."""
from fractions import Fraction as F
from itertools import combinations,product
from math import prod


def check():
    # A one-cell minimizing witness, in pair order 12,13,14,23,24,34.
    costs = {
        "disjoint": (2, (2,0,0,0,0,0)),
        "path": (3, (0,0,0,2,0,0)),
        "triangle with pendant": (4, (F(1,2),F(1,2),0,F(1,2),0,0)),
        "complete": (6, (F(2,9),)*6),
    }
    pairs = tuple(combinations(range(4),2))
    for size, expected in ((2, (1,1,1,1)), (3, (0,0,1,1)),
                           (4, (0,0,0,1)), (5, (0,0,0,0))):
        flags = []
        for marked, vals in costs.values():
            seam = sum(vals[i] for x in product(range(size),repeat=4)
                       for i,(a,b) in enumerate(pairs) if x[a]==x[b]==size-1)
            assert seam == size**2*sum(vals)
            low,high = F(314,100*size**2),F(22,7*size**2)
            eb_low = size**4*marked*(low**2/2-high**4/24)
            eb_high = size**4*marked*high**2/2
            assert seam < eb_low or seam > eb_high
            flags.append(int(seam < eb_low))
        assert tuple(flags) == expected
        print("L",size,"seam smaller in disjoint/path/paw/complete",flags)
    lengths = (4,4,2,3)
    areas = [lengths[a]*lengths[b] for a,b in pairs]
    weighted = prod(lengths)*sum(F(c,a*a) for c,a in zip(costs["disjoint"][1],areas))
    assert weighted == F(2*prod(lengths),max(areas)**2)
    print("unequal rectangular disjoint weighted relaxation equals coarse bound:",weighted)


if __name__ == "__main__":
    check()

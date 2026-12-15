"""R491 paired Wilson-fiber reader comparison and descriptive pilot summary."""

from argparse import ArgumentParser
from fractions import Fraction
import json
import math
from pathlib import Path
from statistics import fmean, variance


CELLS = ((2, 0), (2, 8), (2, 32), (4, 0), (4, 8), (4, 32), (4, 128))
FRAMES = 1024
TOL = 2e-8


def require(test, message):
    if not test:
        raise ValueError(message)


def read_stream(path, cell, replica):
    dim, beta = CELLS[cell]
    rows = []
    for frame, line in enumerate(path.read_text().splitlines()):
        tag, c, d, b, r, i, *values = line.split()
        require(tag == "SCORE" and len(values) == 5, f"bad schema: {path.name}")
        require((int(c), int(d), float(b), int(r), int(i)) ==
                (cell, dim, beta, replica, frame), f"incorrect key: {path.name}")
        score, tangent, response, h2, h4 = map(float, values)
        numbers = (score, tangent, response, h2, h4)
        require(all(map(math.isfinite, numbers)), f"nonfinite entry: {path.name}")
        require(-TOL <= h2 <= 1 + TOL and abs(h4 - h2**2) <= TOL,
                f"bad Haar mark: {path.name}")
        require(abs(tangent - score**2 - response) <= TOL, f"response identity: {path.name}")
        if beta == 0:
            require(score == tangent == response == 0, f"beta-zero exact response: {path.name}")
        rows.append(numbers)
    require(len(rows) == FRAMES, f"incomplete stream: {path.name}")
    return rows


def intervals(beta):
    """Exact truncated Bessel series with positive geometric tail bounds."""
    order = 128
    z = Fraction(beta, 2)
    series_ratio = z**2 / (order + 1)**2
    order_ratio = Fraction(beta, order)**4
    dlow = dhi = nlow = nhi = Fraction(0)
    for m in range(1, order + 1):
        term = z**m / math.factorial(m)
        partial = term
        for k in range(1, order + 1):
            term *= z**2 / (k * (m + k))
            partial += term
        bound = partial + term * series_ratio / (1 - series_ratio)
        dlo, dup = m**2 * partial**4, m**2 * bound**4
        dlow += dlo
        dhi += dup
        nlow += (m * m - 1) * dlo
        nhi += (m * m - 1) * dup
    dhi += dup * order_ratio / (1 - order_ratio)
    nhi += (order**2 - 1) * dup * order_ratio / (1 - order_ratio)
    lower = Fraction(4, 3) * nlow / dhi - beta
    upper = Fraction(4, 3) * nhi / dlow - beta
    require(upper - lower < Fraction(1, 10**30), "reference width")
    return (float(lower), float(upper))


def half_or_quarter(chains, pieces, index):
    width = len(chains[0]) // pieces
    return [fmean(chain[k][index] for chain in chains for k in range(left, left + width))
            for left in range(0, len(chains[0]), width)]


def summarize(chains, cell, largest_error):
    dim, beta = CELLS[cell]
    merged = [row for chain in chains for row in chain]
    names = ("score", "tangent", "response", "first_scalar_squared", "first_scalar_fourth")
    results = dict(cell=cell, dimension=dim, beta=beta, paired_frames=len(merged),
                   maximum_reader_error=largest_error)
    results["means"] = {name: fmean(row[i] for row in merged) for i, name in enumerate(names)}
    results["response_halves"] = half_or_quarter(chains, 2, 2)
    results["response_quarters"] = half_or_quarter(chains, 4, 2)
    results["replica_response_quarters"] = [half_or_quarter([c], 4, 2) for c in chains]
    results["block_variance"] = {}
    for size in (1, 8, 16, 32, 64, 128, 256):
        blocks = [fmean(row[2] for row in chain[k:k + size])
                  for chain in chains for k in range(0, FRAMES, size)]
        results["block_variance"][size] = dict(blocks=len(blocks),
                                               length_times_variance=size * variance(blocks))
    means = results["means"]
    if beta == 0:
        results["predictions"] = {
            "haar_second": abs(means["first_scalar_squared"] - .25) <= .03,
            "haar_fourth": abs(means["first_scalar_fourth"] - .125) <= .025,
        }
    elif dim == 2:
        lo, hi = intervals(beta)
        results["character_reference_rounded"] = [lo, hi]
        results["predictions"] = {"reference_within_point25":
                                  max(lo - means["response"], means["response"] - hi) <= .25}
    elif beta == 128:
        results["one_loop_reference_rounded"] = -1.82654204592
        results["predictions"] = {"reference_within_point30":
                                  abs(means["response"] + 1.82654204592) <= .30,
                                  "half_difference_at_most_point30":
                                  abs(results["response_halves"][0] -
                                      results["response_halves"][1]) <= .30}
    return results


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("cell", type=int, choices=range(len(CELLS)))
    parser.add_argument("primary", type=Path)
    parser.add_argument("independent", type=Path)
    args = parser.parse_args()
    chains = []
    largest_error = 0.0
    for replica in range(4):
        name = f"c{args.cell}r{replica}.rows"
        left = read_stream(args.primary / name, args.cell, replica)
        right = read_stream(args.independent / name, args.cell, replica)
        for x, y in zip(left, right):
            largest_error = max(largest_error, *(abs(a - b) for a, b in zip(x, y)))
        require(largest_error <= TOL, f"paired reader discrepancy: {largest_error}")
        chains.append(left)
    print(json.dumps(summarize(chains, args.cell, largest_error), indent=2, sort_keys=True))


if __name__ == "__main__":
    main()

"""Validate core Wilson determinant rows and report soft-momentum responses."""

from argparse import ArgumentParser
import math
from pathlib import Path


TOL = 3e-8
SOFT = ("1/8", "1/16", "1/32", "1/64")


def require(test, message):
    if not test:
        raise ValueError(message)


def expected(d, n, family):
    if d == 2:
        keys = {("pi", 1), ("pi", 0)}
        if n != 2:
            keys.add(("mode1", 1))
        return {(d, n, q, mu) for q, mu in keys}
    ids = ("zero", "pi", *SOFT) if family == "core" else ("zero", *SOFT[:2])
    result = {(d, n, q, 1) for q in ids}
    if family == "core":
        result.add((d, n, "pi", 0))
    return result


def read_rows(path, expected_keys):
    output = {}
    for line in path.read_text().splitlines():
        tag, d, n, q, mu, *values = line.split()
        key = (int(d), int(n), q, int(mu))
        require(tag == "SYM" and key not in output and len(values) == 5,
                f"invalid row in {path.name}: {line}")
        terms = tuple(map(float, values))
        require(all(map(math.isfinite, terms)), f"nonfinite row {key}")
        classical, long, trans, phase, total = terms
        require(classical >= -TOL and long <= TOL and phase <= TOL, f"sign error {key}")
        require(abs(long + trans + phase - total) <= TOL, f"total mismatch {key}")
        if int(mu) == 0:
            require(abs(classical) <= TOL and abs(total) <= TOL, f"gradient test {key}")
        elif int(d) == 2:
            v = math.pi if q == "pi" else 2 * math.pi / int(n)
            s2 = math.sin(v / 2) ** 2
            require(abs(classical - s2) <= TOL and abs(total + 13 * s2 / 8) <= TOL,
                    f"disk control {key}")
        output[key] = terms
    extra = set(output) - expected_keys
    d, n, _, _ = next(iter(expected_keys))
    allowed = {(d, n, "pi", 0)} if d == 4 and n in (10, 12, 16) else set()
    require(expected_keys <= set(output) and extra <= allowed,
            f"missing or unexpected keys: {path.name}")
    return output


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("family", choices=("core", "stretch"))
    parser.add_argument("dimension", type=int, choices=(2, 4))
    parser.add_argument("mesh", type=int)
    parser.add_argument("streams", type=Path, nargs="+")
    args = parser.parse_args()
    keys = expected(args.dimension, args.mesh, args.family)
    streams = [read_rows(path, keys) for path in args.streams]
    worst = 0.0
    for key in sorted(keys):
        components = list(zip(*(data[key] for data in streams)))
        error = max(max(values) - min(values) for values in components)
        require(error <= TOL, f"independent field mismatch {key}: {error}")
        worst = max(worst, error)
    print(args.dimension, args.mesh, args.family, "rows", len(keys),
          "streams", len(streams), "max_error", format(worst, ".17g"))
    for d, n, q, mu in sorted(keys):
        if q in SOFT:
            numerator, denominator = map(int, q.split("/"))
            divisor = 4 * math.sin(numerator / denominator / 2) ** 2
            base = (d, n, "zero", mu)
            central = streams[0]
            differences = [(p - p0) / divisor
                           for p, p0 in zip(central[(d, n, q, mu)], central[base])]
            print("NORM", d, n, q, mu, *(format(x, ".17g") for x in differences))


if __name__ == "__main__":
    main()

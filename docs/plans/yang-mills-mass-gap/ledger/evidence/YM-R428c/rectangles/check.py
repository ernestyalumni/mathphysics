"""L4b. Require the L3d control, then display integer costs rounded up."""
from pathlib import Path
import sys


def check(condition, message):
    if not condition:
        raise ValueError(message)


def parse(data):
    return [list(map(int, line.split())) for line in data.splitlines()]


def main(path):
    data = Path("cost.txt").read_bytes()
    check(data == Path("other-cost.txt").read_bytes(), "independent contraction")
    rows = parse(data)
    control = [x[1:] for x in parse(Path(path).read_bytes()) if x[0:3] == [2, 16, 4]]
    check([x[1:] for x in rows if x[0] == 5] == control, "L3d equality")
    check([x[:5] for x in rows] == [[i, 16, 4, k, 97862] for i in range(6) for k in range(5)],
          "grid")
    for x in rows:
        check(len(x) == 9 and 0 < x[7] <= x[5] and x[8] == x[6]+x[7], "terms")
    for i in range(6):
        test = min((x for x in rows if x[0] == i), key=lambda x: x[8])
        print("case", i, "iteration", test[3], "electric upper 1e-15",
              -(-test[8]//10**15), "gain", test[8] < test[5])
        if i == 3:
            print("case 3 below 1.3e-6", test[8] < 13*10**23)


if __name__ == "__main__":
    main(sys.argv[1])

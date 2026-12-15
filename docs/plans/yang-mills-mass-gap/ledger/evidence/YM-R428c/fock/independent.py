"""L5c. ARM reduction with the local Qwen color and quadrature functions."""
import math
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from individual import levels, logtraces


def main():
    multiplicities = levels()
    assert multiplicities.get(()) == 1
    assert multiplicities.get(((2, 2),)) == 6
    with open('other-levels.txt', 'w', encoding='ascii') as f:
        for key, m in sorted(multiplicities.items()):
            print(key, m, file=f)
    energies = sorted((math.fsum(c*math.sqrt(d) for d, c in key), m)
                      for key, m in multiplicities.items())
    assert all(0 <= e <= 8+1e-10 for e, m in energies)
    previous = {h: logtraces(h/4) for h in (1, 2, 4, 8, 16)}
    for h in (1, 2, 4, 8):
        singlet, total = previous[h]
        print('logZ', h, singlet)
        print('logAll', h, total)
        print('H', h, 2*singlet-previous[2*h][0])
        sums = []
        for en, count in energies:
            take = min(4096-len(sums), count)
            sums.extend([math.exp(-math.pi*h*en/4-singlet)]*take)
            if len(sums) == 4096:
                break
        for r in (1, 7, 32, 64, 96, 256, 1024, 4096):
            if r <= len(sums):
                print('retained', h, r, math.fsum(sums[:r]))
            else:
                print('unfilled', h, r)


if __name__ == '__main__':
    main()

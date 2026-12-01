"""Check the twist-only seed test on exact Z2 data for the 1x2x2x2 and 2x2x2x2 tori."""
from argparse import ArgumentParser
from fractions import Fraction
from math import factorial
from pathlib import Path
from runpy import run_path

WEIGHT = Fraction(4777, 5000)  # exp(-2 beta)
EVIDENCE = Path(__file__).resolve().parents[1]

def partition(box, twist):
    file = EVIDENCE / 'YM-R12' / f'b{box}-{twist}.txt'
    header, *lines = file.read_text().splitlines()
    rank = int(header.split('rank ')[1].split()[0])
    terms = [tuple(map(int, line.split())) for line in lines if line.strip() and not line.startswith('#')]
    assert sum(count for _, count in terms) == 2**rank
    return sum(count * WEIGHT**order for order, count in terms) / 2**rank

def kinetic(twist):
    # Trace with one time step: a center cut preserves the spatial plaquette weight.
    # Only the eight temporal vertex signs remain in the ratio.
    total = 0
    for signs in range(256):
        negative = 0
        for x in range(8):
            for axis in range(3):
                y = x ^ (1 << axis)
                cut = ((x & twist) >> axis) & 1
                negative += ((signs >> x) ^ (signs >> y) ^ cut) & 1
        total += WEIGHT**negative
    return total

def main(walsh):
    names = ['none', '01', '01-02', '01-02-03']
    z = [partition(1222, names[k.bit_count()]) for k in range(8)]
    ratios = [value / z[0] for value in z]
    direct = [kinetic(k) for k in range(8)]
    assert ratios == [value / direct[0] for value in direct]
    w = sum(ratios) / 8
    purity = partition(2222, 'none') / z[0]**2
    if walsh:
        sheet = run_path(str(walsh))['Slice']((2, 2, 2))
        first, second, normalizer = sheet.traces(WEIGHT)
        assert Fraction(first, normalizer) == z[0]
        assert Fraction(second, normalizer**2) == partition(2222, 'none')
        assert Fraction(second, first**2) == purity
    lower = sum(Fraction(-1, 80)**j / factorial(j) for j in range(6))
    upper = lower + Fraction(1, 80)**6 / factorial(6)
    envelope = w*w + (1-w)**2
    assert w > Fraction(1, 2) and purity < lower < upper < envelope
    print(f'face weight {WEIGHT}; sum of seven twist deficits {float(8*(1-w)):.12f}')
    print(f'full purity {float(purity):.12f}; necessary-test envelope {float(envelope):.12f}')
    print(f'exact lower/upper enclosures for exp(-1/80): {lower}, {upper}')
    print('eight separate twists matched the direct temporal-link sum; twist criterion passes; seed fails')
    if walsh: print('complete purity matched independent full spatial-orbit Walsh transfer exactly')

if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--walsh', type=Path, help='optional frozen R21 exact_cube.py for independent full transfer')
    main(parser.parse_args().walsh)

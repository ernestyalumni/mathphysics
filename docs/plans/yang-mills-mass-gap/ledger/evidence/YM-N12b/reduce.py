"""Replay registered Wilson thermal contrasts from the complete raw 32-stream panel."""
import csv
from decimal import Decimal
import hashlib
import math
from pathlib import Path
import statistics
import sys

SCALE = 10**24
CRITICAL = 2.13144955
COUNTS = {6: 1024, 12: 4096}


def sha256(path):
    digest = hashlib.sha256()
    with path.open('rb') as source:
        for block in iter(lambda: source.read(1 << 20), b''):
            digest.update(block)
    return digest.hexdigest()


def integer(value):
    exact = Decimal(value).scaleb(24)
    if exact != exact.to_integral_value():
        raise ValueError('decimal exceeds fixed precision: ' + value)
    return int(exact)


def one_stream(path, period, count):
    halves = [0, 0]
    variances = 0
    rounding_sum = 0
    with path.open() as source:
        rows = csv.reader(source, delimiter='\t')
        for sample in range(count):
            for level in range(4):
                row = next(rows)
                if int(row[0]) != level or len(row) != period+1:
                    raise ValueError(f'invalid slice row at {sample}, {level}')
                if level != 1:
                    continue
                decimal_row = [Decimal(v) for v in row[1:]]
                values = [integer(v) for v in row[1:]]
                # Twice the half-unit rounding radii have the same scale as values.
                diameter = [int(Decimal(1).scaleb(v.as_tuple().exponent+24)) for v in decimal_row]
                differences = [values[(i+1) % period]-values[i] for i in range(period)]
                error2 = [diameter[(i+1) % period]+diameter[i] for i in range(period)]
                for t, d in enumerate(differences):
                    j = (t+4) % period
                    k = (t+3) % period
                    h = 4*differences[j] - 3*differences[k]
                    eh = 4*error2[j]+3*error2[k]
                    halves[int(2*sample >= count)] += d*h
                    rounding_sum += 2*abs(d)*eh+2*abs(h)*error2[t]+error2[t]*eh
                variances += period*sum(v*v for v in values)-sum(values)**2
        if next(rows, None) is not None:
            raise ValueError('unexpected trailing measurement')
    unit = 4*period*count*SCALE*SCALE
    first, second = (2*v/unit for v in halves)
    moment = sum(halves)/unit
    # Absolute product error divided by the same 4*period*count and two doubled radii.
    radius = rounding_sum/(4*unit)
    variance = variances/(count*period**2*SCALE*SCALE)
    return (moment, first, second, radius, variance)


def main(root):
    for period, count in COUNTS.items():
        means, radii, variances = [], [], []
        for index in range(1, 17):
            seed = (202612071200 if period == 6 else 202612072400) + index
            filename = f'panel-T{period}-{seed}-plaq.tsv'
            path = root / filename
            moment, first, second, radius, variance = one_stream(path, period, count)
            print('stream', period, seed, count, *(f'{value:.14e}' for value in
                (moment, first, second, radius, variance)), sha256(path))
            means.append(moment)
            radii.append(radius)
            variances.append(variance)
        mean = statistics.mean(means)
        se = statistics.stdev(means)/math.sqrt(len(means))
        # The sample SE is ||P x||/sqrt(n(n-1)); projection P contracts.
        se_radius = math.sqrt(sum(r*r for r in radii)/(len(radii)*(len(radii)-1)))
        allowance = statistics.mean(radii) + CRITICAL*se_radius
        margin = CRITICAL*se+allowance
        print('result', period, *(f'{x:.14e}' for x in (mean, se, mean-margin,
            mean+margin, allowance, statistics.mean(variances), mean/statistics.mean(variances))))


if __name__ == '__main__':
    main(Path(sys.argv[1]))

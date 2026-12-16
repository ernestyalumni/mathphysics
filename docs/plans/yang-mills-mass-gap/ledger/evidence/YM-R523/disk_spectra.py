"""Independent Poisson and Bessel-ratio constructions of disk traces."""

from fractions import Fraction as Q

from dyadic_scalar import ceil_div

BETAS = (16, 32, 64, 128, 256, 512, 1024)
DEGREES = (2, 4, 5, 8)


def poisson_probabilities(grid, mu):
    """Poisson probabilities enclosed by positive ratios about their mode."""
    cutoff = 2*mu+256
    relative = [grid.zero]*(cutoff+1)
    relative[mu] = grid.one
    for k in range(mu, 0, -1):
        relative[k-1] = grid.scale(relative[k], k, mu)
    for k in range(mu+1, cutoff+1):
        relative[k] = grid.scale(relative[k-1], mu, k)
    kept = grid.sum(relative)
    tail = grid.scale(relative[-1], mu, cutoff+1-mu)[1]
    norm = kept[0], kept[1]+tail
    probabilities = [grid.divide(weight, norm) for weight in relative]
    discarded = grid.divide((0, tail), norm)[1]
    return probabilities, discarded


def poisson_characters(grid, beta, cutoff):
    probabilities, discarded = poisson_probabilities(grid, beta//2)
    lower, upper = zip(*probabilities)
    out = []
    for d in range(1, cutoff+1):
        lower_sum = sum(p*q for p, q in zip(lower, lower[d:]))
        upper_sum = sum(p*q for p, q in zip(upper, upper[d:]))
        correlation = lower_sum//grid.unit, ceil_div(upper_sum, grid.unit)+discarded
        out.append(grid.scale(correlation, 2, beta))
    return out


def bessel_ratios(grid, x, cutoff):
    """Enclose I_{j+1}(x)/I_j(x), j=0,...,cutoff-1 by a backward recurrence."""
    last = cutoff+x+64
    ratio = grid.exact(0, Q(x, 2*(last+1)))
    kept = [grid.zero]*cutoff
    for j in range(last-1, -1, -1):
        ratio = grid.divide(grid.exact(x),
                            grid.add(grid.exact(2*(j+1)), grid.scale(ratio, x)))
        if j < cutoff:
            kept[j] = ratio
    return kept


def geometric_d_weight(cutoff, q):
    if not 0 < q < 1:
        raise ValueError("geometric factor should lie inside (0,1)")
    return (cutoff**2)*q/(1-q) + 2*cutoff*q/(1-q)**2 + q*(1+q)/(1-q)**3


def weighted_trace(grid, characters, x, n):
    d_max = len(characters)
    whole = grid.sum(grid.scale(grid.positive_power(c, n), d*d)
                     for d, c in enumerate(characters, 1))
    factor = geometric_d_weight(d_max, Q(x, 2*(d_max+1))**n)
    tail = grid.multiply(grid.positive_power(characters[-1], n), grid.exact(factor))[1]
    return whole[0], whole[1]+tail


def absolute_dimension_one(grid, x):
    """Use the exact full Fourier normalization, e^x/I_0(x)."""
    cutoff = x//2+192
    ratios = bessel_ratios(grid, x, cutoff)
    relative = grid.one
    tail_factor = Q(x, 2*(cutoff+1)-x)
    normalized_sum = grid.one
    for ratio in ratios:
        relative = grid.multiply(relative, ratio)
        normalized_sum = grid.add(normalized_sum, grid.scale(relative, 2))
    tail = grid.multiply(relative, grid.exact(2*tail_factor))[1]
    partition = normalized_sum[0], normalized_sum[1]+tail
    return grid.scale(grid.divide(ratios[0], partition), 2, x)


def traces_from_poisson(grid, beta):
    cutoff = beta//2+128
    characters = poisson_characters(grid, beta, cutoff)
    return {n: weighted_trace(grid, characters, beta, n) for n in DEGREES}


def traces_from_ratios(grid, beta):
    cutoff = beta//2+128
    ratios = bessel_ratios(grid, beta, cutoff)
    relative = grid.one
    characters = [relative]
    for ratio in ratios[1:]:
        relative = grid.multiply(relative, ratio)
        characters.append(relative)
    relative_traces = {n: weighted_trace(grid, characters, beta, n) for n in DEGREES}
    disk_two = absolute_dimension_one(grid, 2*beta)
    vacuum = grid.sqrt(grid.divide(disk_two, relative_traces[2]))
    return {
        n: disk_two if n == 2 else grid.multiply(relative_traces[n], grid.positive_power(vacuum, n))
        for n in DEGREES
    }

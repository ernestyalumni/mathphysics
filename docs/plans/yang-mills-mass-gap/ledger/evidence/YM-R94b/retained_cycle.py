"""Four-link signed source and one-copy SU(2) cycle checks with rational arithmetic."""

from fractions import Fraction as Q
from itertools import combinations, product
from math import prod


# Signed indices for 1, i, j, k. These eight unit quaternions integrate constants
# and linear coordinates with Haar exactly, and quadratic coordinates as well.
GROUP = (1, 2, 3, 4, -1, -2, -3, -4)
TABLE = ((1, 2, 3, 4), (2, -1, 4, -3), (3, -4, -1, 2), (4, 3, -2, -1))


def multiply(left, right):
    sign = 1 if (left > 0) == (right > 0) else -1
    return sign * TABLE[abs(left)-1][abs(right)-1]


def inverse(value):
    return value if abs(value) == 1 else -value


def loop_trace(edges):
    a, b, c, d = edges
    value = multiply(multiply(a, b), multiply(inverse(c), inverse(d)))
    return value if abs(value) == 1 else 0


def channel(table, coordinate, strength):
    # For functions affine in each individual quaternion, translated Wilson
    # integration with fundamental mean r exactly equals r*value+(1-r)*Haar_mean.
    output = {}
    for rest in product(GROUP, repeat=3):
        keys = [rest[:coordinate] + (g,) + rest[coordinate:] for g in GROUP]
        average = sum(table[key] for key in keys) / len(keys)
        for key in keys:
            output[key] = strength*table[key] + (1-strength)*average
    return output


def cycles():
    c = Q(1, 40)
    traces = {key: loop_trace(key) for key in product(GROUP, repeat=4)}
    expected = {key: 1+c*value for key, value in traces.items()}
    for r in (Q(1, 2), Q(3, 4)):
        a = c/r**4
        assert 0 < a < 1
        law = {key: 1+a*value for key, value in traces.items()}
        for coordinate in range(4):
            law = channel(law, coordinate, r)
        assert law == expected
        mass = sum(law.values())/len(law)
        mean_trace = sum(law[key]*value for key, value in traces.items())/len(law)
        assert mass == 1 and mean_trace == c/4
        # This translated cubature is exact for the paired first moments too.
        p = {g: (1-r)/8 + r*(g == 1) for g in GROUP}
        overlap = sum(p[g]*p[h]*loop_trace((g, 1, h, 1)) for g,h in product(GROUP, repeat=2))
        assert overlap == r**2
        print(f'r={r}, predictor amplitude={a}, one-copy mean={mean_trace}, paired overlap={overlap}')
    print(f'{len(traces)} quaternion tests agree for all four-coordinate densities; Haar mass=1.')


def activities():
    vacuum = [Q(-2, 7), Q(3, 11), Q(-5, 13), Q(1, 2)]
    marked = [Q(4, 7), Q(-1, 9), Q(0), Q(2, 5)]
    total = Q(0)
    for count in range(1, len(vacuum)+1):
        for selection in combinations(range(len(vacuum)), count):
            total += sum(abs(marked[i])*prod(abs(vacuum[j]) for j in selection if i != j)
                         for i in selection)
    expansion = sum(abs(z)*prod(1+abs(b) for j,b in enumerate(vacuum) if j != i)
                    for i,z in enumerate(marked))
    assert total == expansion <= sum(map(abs, marked))*prod(1+abs(b) for b in vacuum)
    print(f'signed marked gas: termwise absolute expansion={expansion}, product bound verified.')


def bridge():
    # Two hidden seams and independent positive/negative noise. At fixed seams
    # the future native-style signed mark can have arbitrarily large L1 norm.
    r = Q(1, 2)
    for amplitude in [2, 10**5]:
        absolute = reflected = overlap = Q(0)
        for s, t, positive, negative in product((-1, 1), repeat=4):
            base = s + Q(t, 2)
            future = base + amplitude*positive
            past_copy = base + amplitude*negative
            absolute += abs(future) / 16
            reflected += future * past_copy / 16
            for noise in product((-1, 1), repeat=4):
                probability = prod((1+r*x)/2 for x in noise)
                past_cycle = s * prod(noise)
                overlap += probability * future * past_cycle / 16
        assert absolute == amplitude and reflected == Q(5, 4)
        assert overlap == r**4 and (overlap/r**4)**2 <= reflected
        print(f'bridge fine L1={absolute}, reflected variance={reflected}, noisy past cycle overlap={overlap}')


if __name__ == '__main__':
    cycles()
    activities()
    bridge()

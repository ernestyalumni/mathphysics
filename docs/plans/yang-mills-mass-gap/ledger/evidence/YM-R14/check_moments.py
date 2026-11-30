"""Exact controls for finite vacuum moments and reflected thermal correlations."""
from fractions import Fraction as F
from math import prod


def moment(measure, degree):
    return sum(weight * z**degree for z, weight in measure)


def matched_measures(degree):
    # Distinct allowed nodes and one forbidden node. Lagrange interpolation
    # cancels the leading coefficient of every polynomial of degree <= degree.
    nodes = [F(j, 2*(degree+1)) for j in range(degree)] + [F(1), F(3,4)]
    signed = [(z, 1/prod(z-y for y in nodes if z != y)) for z in nodes]
    positive = [(z, w) for z, w in signed if w > 0]
    negative = [(z, -w) for z, w in signed if w < 0]
    mass = moment(positive, 0)
    measures = [[(z, w/mass) for z, w in part] for part in (positive, negative)]
    assert all(moment(measures[0], m) == moment(measures[1], m) for m in range(degree+1))
    assert moment(measures[0], 0) == moment(measures[1], 0) == 1
    assert sorted(any(F(1,2)<z<1 for z, w in measure) for measure in measures) == [False, True]


def reflected_trace(weights, transitions, k, period):
    """Weights are one-step heat eigenvalues, transitions are |A_ji| squared."""
    dim = len(weights)
    w = lambda i, j: weights[i]**(period-k) * weights[j]**k * transitions[j][i]
    block = sum(w(i, j) for i in range(1,dim) for j in range(1,dim))
    total = sum(w(i, j) for i in range(dim) for j in range(dim))
    forward = sum(w(0, j) for j in range(dim))
    mirror_excited = sum(w(i, 0) for i in range(1,dim))
    u = sum(wi**period for wi in weights[1:])
    bound = max(max(sum(row) for row in transitions), max(sum(col) for col in zip(*transitions)))
    assert total == forward + mirror_excited + block
    assert block <= bound*u
    assert abs(total/(1+u)-forward) <= (mirror_excited+bound*u)/(1+u)


if __name__ == '__main__':
    first = [(F(0),F(1,6)), (F(1,2),F(2,3)), (F(1),F(1,6))]
    second = [(F(1,4),F(5,9)), (F(3,4),F(1,3)), (F(1),F(1,9))]
    assert [moment(first,m) for m in range(3)] == [moment(second,m) for m in range(3)] == [1,F(1,2),F(1,3)]
    for degree in range(1,31):
        matched_measures(degree)
    rows = [[1,4,0],[9,1,16],[0,1,1]]
    for period in range(1,21):
        for k in range(period+1):
            reflected_trace([1,F(2,3),F(1,6)],rows,k,period)
    for denominator in range(2,21):
        x = F(1,denominator)
        # Heat step x, period 2, midpoint 1 and a two-level exchange.
        u = x*x
        assert 2*x/(1+u)-x == x*(1-u)/(1+u)
    print('Matched moments for degrees 0 through 2 in the explicit pair and all degrees 1–30 in the general construction.')
    print('All 230 finite thermal block decompositions and 19 sharp midpoint controls passed.')

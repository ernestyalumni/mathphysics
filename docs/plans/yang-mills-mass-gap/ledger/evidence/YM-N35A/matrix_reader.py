#!/usr/bin/env python3
"""Exact joint-law and prediction-matrix construction for N35A."""
from fractions import Fraction as F
from itertools import product
from math import prod
import csv
import sys

Q = F(1, 2)
FIELDS = ("period", "t", "rates", "tag", "T1", "T2", "T12", "T121", "T122",
          "M2c", "M4c", "M8c", "edge", "tag_edge", "tail", "defect", "tag_bound")
RATE_LISTS = ((F(1, 2),), (F(3, 4),), (F(1, 2),)*3,
              (F(1, 2), F(3, 4), F(1, 2)))


def transition(r, steps, x, y):
    return (1 + r**steps*x*y)/2


def joint(period, t, rates, j, retained):
    """Exact joint mass of full ancestor and retained terminal tag."""
    states = list(product((-1, 1), repeat=len(rates)))
    tags = list(product((-1, 1), repeat=len(retained)))
    tag_index = {tag: index for index, tag in enumerate(tags)}
    table = [[F(0) for tag in tags] for x in states]
    for xi, x in enumerate(states):
        for y in states:
            mass = prod(transition(r, t-j, 1, a)
                        * transition(r, j, a, b)
                        * transition(r, period-t, b, 1)
                        / transition(r, period, 1, 1)
                        for r, a, b in zip(rates, x, y))
            col = tag_index[tuple(y[i] for i in retained)]
            table[xi][col] += mass
    assert sum(map(sum, table)) == 1
    return table


def prediction(table):
    row_mass = [sum(row) for row in table]
    col_mass = [sum(col) for col in zip(*table)]
    assert min(row_mass + col_mass) > 0
    d = len(col_mass)
    mat = [[sum(row[y] * row[yp] / (px * col_mass[y])
                 for row, px in zip(table, row_mass))
            for yp in range(d)] for y in range(d)]
    assert all(sum(row) == 1 for row in mat)
    assert all(col_mass[i]*mat[i][j] == col_mass[j]*mat[j][i]
               for i in range(d) for j in range(d))
    return mat


def multiply(a, b):
    cols = list(zip(*b))
    return [[sum(x*y for x, y in zip(row, col)) for col in cols] for row in a]


def trace(mat):
    return sum(row[i] for i, row in enumerate(mat))


def power(mat, m):
    if m == 1:
        return mat
    half = power(mat, m//2)
    squared = multiply(half, half)
    return multiply(squared, mat) if m % 2 else squared


def mixed(a, b):
    return [[(1+Q)*x-y for x, y in zip(arow, brow)]
            for arow, brow in zip(a, b)]


def spectrum(period, t, rates):
    """Centered eigenvalues from local 2x2 row matrices, no scalar covariance formula."""
    k1, k2 = [], []
    for r in rates:
        c = [trace(prediction(joint(period, t, (r,), j, (0,))))-1 for j in (1, 2)]
        assert 0 <= c[1] <= c[0] <= 1
        k1.append(c[0])
        k2.append(c[1])
    values = []
    for mask in product((0, 1), repeat=len(rates)):
        if any(mask):
            a = prod(k for k, take in zip(k1, mask) if take)
            b = prod(k for k, take in zip(k2, mask) if take)
            values.append((1+Q)*a-b)
    assert all(v >= 0 for v in values)
    return values


def records():
    for period in (12, 24, 48):
        t = period//3
        for rates in RATE_LISTS:
            full = tuple(range(len(rates)))
            k1, k2 = (prediction(joint(period,t,rates,j,full)) for j in (1,2))
            m = mixed(k1, k2)
            k12 = multiply(k1,k2)
            words = [trace(k1),trace(k2),trace(k12),
                     trace(multiply(k12,k1)), trace(multiply(k12,k2))]
            ev = spectrum(period,t,rates)
            moments = [trace(power(m,d))-Q**d for d in (2,4,8)]
            assert moments == [sum(x**d for x in ev) for d in (2,4,8)]
            edge = max(ev,default=F(0))
            defect=max(F(0),edge-Q)
            for d,v in zip((2,4,8),moments):
                c=F((d-1)**(d-1),d**d)
                assert defect <= c*Q**(1-d)*v
            cases=[("full",full),("none",())]
            if len(rates)==3:
                cases.append(("first",(0,)))
            for label,keep in cases:
                tag1,tag2=(prediction(joint(period,t,rates,j,keep)) for j in (1,2))
                tev=spectrum(period,t,tuple(rates[i] for i in keep))
                tag_edge=max(tev,default=F(0))
                tag_m=mixed(tag1,tag2)
                assert trace(power(tag_m,2))-Q**2 == sum(x*x for x in tev)
                tail=trace(k1)-trace(tag1)
                tag_bound=max(F(0),tag_edge+(1+Q)*tail-Q)
                assert tail >= 0 and tag_bound >= defect
                if label=="full":
                    assert tail==0 and defect==tag_bound
                if all(r==F(1,2) for r in rates):
                    assert defect==0
                if period==48 and F(3,4) in rates:
                    assert defect>0
                    if label=="first":
                        assert tag_edge<Q
                yield (period,t,";".join(map(str,rates)),label,*words,*moments,
                       edge,tag_edge,tail,defect,tag_bound)


def main():
    writer=csv.writer(sys.stdout,lineterminator="\n")
    writer.writerow(FIELDS)
    data=list(records())
    assert len(data)==30
    writer.writerows(data)


if __name__=="__main__":
    main()

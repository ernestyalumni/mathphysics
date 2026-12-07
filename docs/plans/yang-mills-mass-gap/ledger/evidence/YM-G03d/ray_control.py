"""Exact quaternion-group checks of the two spatial orientations and seam parities."""
from fractions import Fraction
from itertools import product
from math import prod

# Q8 elements are signed indices of the basis (1,i,j,k).
G = tuple(range(1, 5)) + tuple(range(-1, -5, -1))


def mul(a, b):
    sign = 1 if (a > 0) == (b > 0) else -1
    i, j = abs(a), abs(b)
    if i == 1 or j == 1:
        return sign * max(i, j)
    if i == j:
        return -sign
    return sign * (9-i-j) * (1 if (i,j) in ((2,3),(3,4),(4,2)) else -1)


def word(*xs):
    v = 1
    for x in xs:
        v = mul(v, x)
    return v


def inv(x):
    return x if abs(x) == 1 else -x


def scalar(x):
    return x if abs(x) == 1 else 0


# The common base's timelike link is v. The neighboring timelike link is u.
# beta=log(2) makes 2 exp(beta*tau(P)) the integer 1, 2, or 4.
# Omit the common beta from both real infinitesimal insertions.
def terms(v, a, u, backward):
    normal = inv(a) if backward else a
    p = word(v, normal, inv(u), inv(normal))
    return {1: 4, 0: 2, -1: 1}[scalar(p)], scalar(mul(p, 2))


K, plus, minus = {}, {}, {}
for v, u in product(G, repeat=2):
    forward = [terms(v, a, u, False) for a in G]
    back = [terms(v, a, u, True) for a in G]
    K[v,u] = sum(w for w, x in forward)
    plus[v,u] = sum(w*x for w, x in forward)
    minus[v,u] = sum(w*x for w, x in back)
    assert plus[v,u] == minus[v,u]
assert all(K[u,v] == K[v,u] for u,v in product(G, repeat=2))


def power(n):
    m = {(i,j): int(i == j) for i,j in product(G,repeat=2)}
    for _ in range(n):
        m = {(i,j):sum(m[i,k]*K[k,j] for k in G) for i,j in product(G,repeat=2)}
    return m


for n in (3,4,5):
    # Direct finite path sum over all slice variables after independent normal links.
    denominator = numerator = 0
    for cycle in product(G, repeat=n):
        v, next_v, prev_v = cycle[0], cycle[1], cycle[-1]
        middle = prod(K[cycle[k],cycle[k+1]] for k in range(1,n-1))
        denominator += K[v,next_v]*middle*K[v,prev_v]
        numerator += plus[v,next_v]*middle*minus[v,prev_v]
    middle_power = power(n-2)
    reflected = sum(plus[v,u]*middle_power[u,w]*plus[v,w] for v,u,w in product(G,repeat=3))
    den_check = power(n)
    assert denominator == sum(den_check[v,v] for v in G)
    assert numerator == reflected > 0
    print(f"Q8 one-by-{n} tube: opposite-face insertion divided by beta^2 = "
          f"{Fraction(numerator,denominator)} > 0")

# Exact normalization of the backward kernel identity at each Q8 test rotation.
for h, v, u in product(G, repeat=3):
    assert scalar(word(h,inv(v),u)) == scalar(word(v,inv(h),inv(u)))
print("Backward translation scalar identity: all 512 quaternion triples matched")

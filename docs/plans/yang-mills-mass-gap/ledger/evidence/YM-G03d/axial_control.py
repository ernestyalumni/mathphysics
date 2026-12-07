"""Nonabelian forward/reverse axial coordinate and projected heat controls."""
from itertools import permutations, product
from math import exp, log, pi, sqrt
from random import Random

GROUP = tuple(permutations(range(3)))
ID = GROUP[0]
rng = Random(73062026)


def mul(*args):
    ans = ID
    for g in args:
        ans = tuple(ans[i] for i in g)
    return ans


def inv(g):
    return tuple(g.index(i) for i in range(3))


def move(v, axis, by, n):
    a = list(v)
    a[axis] = (a[axis] + by) % n
    return tuple(a)


def tree_edges(vertices):
    edges = []
    for v in sorted(vertices, key=sum):
        if any(v):
            j = next(j for j, x in enumerate(v) if x)
            parent = list(v)
            parent[j] -= 1
            edges.append((tuple(parent), j, v))
    return edges


def frames(tree, vs, n):
    g = {(0,) + v: ID for v in vs}
    for i in range(n - 1):
        for v in vs:
            g[(i + 1,) + v] = mul(g[(i,) + v], tree[i, v])
    return g


def encode(links, n, dim):
    if not dim:
        return {}
    vs = list(product(range(n), repeat=dim - 1))
    root = vs[0]
    tree = {(i,v): links[(i,) + v, 0] for i in range(n - 1) for v in vs}
    g = frames(tree, vs, n)
    tilde = {(v,j): mul(g[v], link, inv(g[move(v,j,1,n)])) for (v,j),link in links.items()}
    assert all(tilde[(i,) + v, 0] == ID for i,v in tree)
    h = {v: tilde[(n - 1,) + v, 0] for v in vs}
    base = {(v,j): tilde[(0,) + v,j + 1] for v in vs for j in range(dim - 1)}
    opened = {(i,v,j): mul(tilde[(i + 1,) + v,j + 1], inv(tilde[(i,) + v,j + 1]))
              for i in range(n - 1) for v,j in base}
    wraps = {(v,j): mul(h[v], base[v,j], inv(h[y]), inv(tilde[(n - 1,) + v,j + 1]))
             for v,j,y in tree_edges(vs)}
    # Check against the original vertex-frame face word after gauge conjugation.
    for i,v,j,word in [(*key,word) for key,word in opened.items()] + [
            (n - 1,v,j,word) for (v,j),word in wraps.items()]:
        x = (i,) + v
        original = mul(links[x,0], links[move(x,0,1,n),j + 1],
                       inv(links[move(x,j + 1,1,n),0]), inv(links[x,j + 1]))
        assert word == mul(g[x],original,inv(g[x]))
    return dict(tree=tree, root=h[root], opened=opened, wraps=wraps, base=encode(base,n,dim-1))


def decode(data, n, dim):
    if not dim:
        return {}
    vs = list(product(range(n), repeat=dim - 1))
    g = frames(data["tree"], vs, n)
    base = decode(data["base"], n, dim - 1)
    transverse = {(0,v,j): link for (v,j),link in base.items()}
    for i in range(n - 1):
        for v,j in base:
            transverse[i+1,v,j] = mul(data["opened"][i,v,j],transverse[i,v,j])
    h = {vs[0]: data["root"]}
    for v,j,y in tree_edges(vs):
        h[y] = mul(inv(transverse[n-1,v,j]), inv(data["wraps"][v,j]), h[v], base[v,j])
    tilde = {((i,)+v,j+1): link for (i,v,j),link in transverse.items()}
    for v in vs:
        for i in range(n):
            tilde[(i,)+v,0] = ID if i < n - 1 else h[v]
    return {(v,j): mul(inv(g[v]), link, g[move(v,j,1,n)]) for (v,j),link in tilde.items()}


def rerandomize(data):
    if not data:
        return {}
    result = {name: {k: rng.choice(GROUP) for k in data[name]}
              for name in ("opened", "wraps", "tree")}
    return dict(result, root=rng.choice(GROUP), base=rerandomize(data["base"]))


for n in (3,4,5):
    for rep in range(8):
        links = {(v,j): rng.choice(GROUP) for v in product(range(n),repeat=3) for j in range(3)}
        data = encode(links,n,3)
        assert decode(data,n,3) == links
        new = rerandomize(data)
        assert encode(decode(new,n,3),n,3) == new
        groups = [data, data["base"], data["base"]["base"]]
        counts = [sum(len(d[k]) for d in groups) for k in ("opened","wraps","tree")]
        assert counts[0]+counts[1] == 2*n**3-2 and counts[2] == n**3-1
    print(f"L={n}: {counts[0]} open and {counts[1]} wrapping face coordinates, "
          f"{counts[2]} gauge coordinates, 3 winding coordinates; forward/inverse checks passed")

# Four vertices and six edges. Test a positive central kernel and integrate every
# gauge variable exactly, including the root. Cutting three edges gives a tree.
edges = [(0,1),(1,2),(2,3),(0,2),(0,3),(1,3)]
def kernel_numerator(g):
    return 15 if g == ID else 3


assert sum(map(kernel_numerator, GROUP)) == 6 * 5
for rep in range(4):
    v = [rng.choice(GROUP) for _ in edges]
    u = [rng.choice(GROUP) for _ in edges]
    full = tree = 0
    for a in product(GROUP,repeat=4):
        prod = 1
        for j,(x,y) in enumerate(edges):
            prod *= kernel_numerator(mul(a[x],v[j],inv(a[y]),inv(u[j])))
            if j == 2:
                tree += prod
        full += prod
    assert tree == 6**4 * 5**3 and full <= 3**3 * 6**4 * 5**6
    print(f"S3 projected tetrahedron {rep}: tree 1 exactly, full {full/(6**4 * 5**6):.9f}, bound 27")

c0 = 8/(3*pi**3)
c1 = pi**2.5/16
ch = exp(1/3)*(3**1.5*sqrt(pi)/4+3+sqrt(3*pi)/2)
B = 20-10*log(c0)+10*log(c1)+15*log(4)
b = 2/3*(exp(1)*ch)**(-2/3)*exp(-2*(log(c1)+2)/3)
assert B < 80 and 1 < c1 < exp(1) and ch < 10
for beta,n in ((1e4,3), (1e8,3), (1e8,8), (1e20,4)):
    a = 1-3/(2*n**3+1)
    lam = beta/(B+3*log(beta)/n**3)
    gain = a*(1.5*log(lam)-log(c1)-2)
    t = (exp(1)*ch)**(2/3)*exp(-2*gain/3)
    assert 0 < t < 1 and log(ch)-1.5*log(t) <= gain-1+1e-13
    lower = b*lam**a
    assert lower <= (2*n**3+1)/(3*n**3*t) and lower<beta
    print(f"beta={beta:.0e}, L={n}, exponent {a:.8f}, single-face floor {lower:.8g}")
print(f"B={B:.9f}, b={b:.9f}, tuned linear floor coefficient {b*exp(-1.5)/(B+3):.9g}")

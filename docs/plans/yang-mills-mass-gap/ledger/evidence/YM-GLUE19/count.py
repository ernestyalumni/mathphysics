# YM-GLUE19, check of the count: on a torus of side N in dimension D, boxes of n^D sites, links with both ends in the box.
# N0 = boxes containing a link; N(l,l') = boxes containing both. Claim: N(l,l') = (n-1)^2 n^(D-2) for every pair in a common plaquette, and not more for any other pair. N0 = (n-1) n^(D-1).
import itertools, sys
def check(D, n, N):
    add = lambda x, m, s=1: tuple((x[j] + s*(j == m)) % N for j in range(D))
    inbox = lambda b, l: all((l[0][j]-b[j]) % N < n-(j == l[1]) for j in range(D))
    sites = list(itertools.product(range(N), repeat=D)); l0 = (tuple([0]*D), 0); B = [b for b in sites if inbox(b, l0)]; adj = set()
    x, m = l0
    for k in range(D):
        if k == m: continue
        for y in (x, add(x, k, -1)): adj |= {(y, m), (add(y, m), k), (add(y, k), m), (y, k)}
    adj.discard(l0); a, o = set(), 0
    for y in sites:
        for k in range(D):
            l = (y, k)
            if l == l0: continue
            c = sum(inbox(b, l) for b in B)
            if l in adj: a.add(c)
            else: o = max(o, c)
    return len(B), sorted(a), o, len(adj)
for D, n, N in ((2,2,4),(2,3,6),(3,2,4),(3,3,6),(3,4,8),(4,2,4),(4,3,6)):
    N0, a, o, k = check(D, n, N); print(f"D={D} n={n} N={N}: boxes per link {N0} (formula {(n-1)*n**(D-1)}), per adjacent pair {a} (formula {(n-1)**2*n**(D-2)}), largest for other pairs {o}, neighbors {k}, threshold {1-a[0]/N0:.4f}"); assert a == [(n-1)**2*n**(D-2)] and N0 == (n-1)*n**(D-1) and o <= a[0]

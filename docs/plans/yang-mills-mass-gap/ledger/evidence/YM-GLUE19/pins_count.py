# YM-GLUE19, constants of the corollary on rare pins, D = 4. For a link l: over all l' without a common plaquette with l,
#   M(l,l') = number of boxes b of n^4 sites that contain l and have l' as a pin (l' outside b, in a plaquette with a link of b); ratio M/(N1 - N(l,l')).
#   Y = largest number of pins of a box without a common plaquette with a given link of the box.
import itertools
def run(n, D=4):
    ad = lambda x, m, s=1: tuple(x[j]+s*(j == m) for j in range(D)); N0, N1 = (n-1)*n**(D-1), (n-1)**2*n**(D-2)
    def nb(l):
        x, m = l; r = set()
        for k in range(D):
            if k != m:
                for y in (x, ad(x, k, -1)): r |= {(y, m), (ad(y, m), k), (ad(y, k), m), (y, k)}
        r.discard(l); return r
    B = [(x, m) for x in itertools.product(range(n), repeat=D) for m in range(D) if x[m] < n-1]; Bs = set(B); pins = set().union(*[nb(l) for l in B])-Bs; M, C, Y = {}, {}, 0
    for l in B:
        if l[1] != 0: continue
        near = nb(l); Y = max(Y, len(pins-near)); sh = lambda q: tuple(a-b for a, b in zip(q[0], l[0]))+(q[1],)
        for q in pins-near: M[sh(q)] = M.get(sh(q), 0)+1
        for q in Bs-near-{l}: C[sh(q)] = C.get(sh(q), 0)+1
    r = max(((v/(N1-C.get(k, 0)) if N1 > C.get(k, 0) else float("inf")), k, v, C.get(k, 0)) for k, v in M.items()); print(f"n {n}: links {len(B)}, pins {len(pins)}, N0 {N0}, N1 {N1}, Y {Y}, largest M/(N1-N) {r[0]:.3f} at displacement {r[1]} (M {r[2]}, N {r[3]})", flush=True)
for n in (2, 3, 4, 6): run(n)

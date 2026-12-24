"""YM-GLUE16, run 5 check. Free (Maxwell) field, one color: heat-bath sweep in the limit beta -> infinity.
A free link becomes the mean of its six staples; links on lines of spacing b stay zero. The decay rate is
read from the gauge-invariant norm |dA|, so no gauge step is needed. Same half-step order as one_step.rs."""
import sys, numpy as np
def rate(L, b, sweeps=60, seeds=4, dirs=(0, 1, 2, 3)):
    # dirs: the directions that are coarsened. (x, m) is held if x_n = 0 mod b for every n in dirs other than m.
    x = np.indices((L,)*4)                                   # coordinates, axis n = direction n
    even = x.sum(0) % 2 == 0
    held = [np.all([x[n] % b == 0 for n in dirs if n != m] + [np.ones((L,)*4, bool)], axis=0) if b else np.zeros((L,)*4, bool) for m in range(4)]
    up = lambda a, n: np.roll(a, -1, axis=n)
    dn = lambda a, n: np.roll(a, 1, axis=n)
    def F2(A):
        return np.sqrt(sum(((A[m] + up(A[n], m) - up(A[m], n) - A[n])**2).sum() for m in range(4) for n in range(m+1, 4)))
    ks = []
    for s in range(seeds):
        rng = np.random.default_rng(s)
        A = [np.where(held[m], 0., rng.normal(size=(L,)*4)) for m in range(4)]
        tr = []
        for t in range(sweeps + 1):
            tr.append(np.log(F2(A)))
            for m in range(4):
                for par in (even, ~even):
                    st = 0.
                    for n in range(4):
                        if n == m: continue
                        st = st + A[n] + up(A[m], n) - up(A[n], m)                       # forward staple
                        st = st + dn(A[m], n) - dn(A[n], n) + up(dn(A[n], n), m)         # backward staple
                    A[m] = np.where(par & ~held[m], st/6., A[m])
        t = np.arange(sweeps//2, sweeps + 1)
        ks.append(-np.polyfit(t, np.array(tr)[t], 1)[0])
    return np.mean(ks), np.std(ks)
for b, L, T in ((2, 8, 200), (2, 12, 200), (4, 8, 1200), (4, 12, 600)):   # |dA| reaches the rounding floor of the gauge part near rate*T = 35
    k, e = rate(L, b, T, 2)
    print(f"b {b} L {L}: decay rate of the free field per sweep {k:.5f} (spread over starts {e:.5f})")
print()
for dirs, T in (((0,), 30), ((0, 1), 60), ((0, 1, 2), 120), ((0, 1, 2, 3), 200)):
    k, e = rate(8, 2, T, 2, dirs)
    print(f"b 2 L 8, directions coarsened {len(dirs)}: decay rate of the free field per sweep {k:.5f} (spread over starts {e:.5f})")

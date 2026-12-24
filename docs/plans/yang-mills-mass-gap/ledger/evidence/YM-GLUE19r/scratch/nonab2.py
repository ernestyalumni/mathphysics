# Exploratory: longer surrogate optimization from several starts, in parallel processes (four at most).
import numpy as np, sys
from multiprocessing import Pool
from nonab import surrogate, normalize, optimize, nl
def job(k):
    rng = np.random.default_rng(100 + k)
    a = float(sys.argv[1]); iters = int(sys.argv[2])
    c, val = optimize(rng.normal(size=(nl, 4)), a, iters, rng)
    # polish with small steps
    c, val = optimize(c, a, iters // 2, rng, step=0.05)
    return val, c
if __name__ == "__main__":
    n = int(sys.argv[3])
    with Pool(4) as p: res = p.map(job, range(n))
    res.sort(key=lambda r: r[0])
    print("surrogate values:", [round(float(r[0]), 4) for r in res])
    np.save('nonab_best.npy', np.array([r[1] for r in res]))
    out = 'out/'
    for i, (val, c) in enumerate(res[:8]):
        w0, low = surrogate(c, a=float(sys.argv[1]), want_vec=True)
        print(i, round(float(val), 4), np.round(low[:5], 3))
        with open(out + 'S9b_nonab_%02d.txt' % i, 'w') as f:
            f.write('# pins 3 c_l from the surrogate search over general directions, surrogate value %.4f\n' % val)
            for l in range(nl): f.write('%.6f %.6f %.6f %.6f\n' % tuple(3.0 * c[l]))

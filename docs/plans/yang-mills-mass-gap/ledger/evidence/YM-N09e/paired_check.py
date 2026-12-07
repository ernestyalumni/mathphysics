"""Independent NumPy check of signed endpoint contrasts on prevalidated matched F6 inputs."""
from pathlib import Path
import sys
import numpy as np

A = 0.125233408511
BETA = 2.3467
X = np.array([-A, -3/32, -2/32, -1/32, 0, 1/32, 2/32, 3/32, A])
BOUNDARIES = np.r_[X[0], (X[:-1] + X[1:]) / 2, X[-1]]
manifest = Path(sys.argv[1])
blocks = np.full((9, 4, 25, 4), np.nan)
for line in manifest.read_text().splitlines():
    if not line.strip() or line.startswith("#"):
        continue
    node, replica, seed, fine, _ = line.split()
    k, r = int(node), int(replica)
    assert int(seed) == 156020000 + 100*k + r
    with (manifest.parent / fine).open() as f:
        f.readline()
        f.readline()
        data = np.loadtxt(f, comments="#")
    assert data.shape == (150000, 3) and np.array_equal(data[:, 0], np.arange(150000))
    p, q = data[:, 1], data[:, 2]
    obs = np.array([np.exp(BETA * (BOUNDARIES[k]-X[k]) * p),
                    np.exp(BETA * (BOUNDARIES[k+1]-X[k]) * p), p, q])
    blocks[k, r] = obs.reshape(4, 25, 6000).mean(axis=2).T
assert np.isfinite(blocks).all()

def contrasts(means):
    left, right, plain, integrated = means.T
    exact = np.log(left/right).sum()
    return np.array([exact + A*BETA*(col[0]+col[-1]) for col in (plain, integrated)])

def jk(values):
    values = np.array(values)
    return (len(values)-1)*values.var(axis=0)

chain_means = blocks.mean(axis=2)
node_means = chain_means.mean(axis=1)
full = contrasts(node_means)
var_group = jk([contrasts(np.delete(chain_means, r, axis=1).mean(axis=1)) for r in range(4)])
var_batch = np.zeros(2)
for k in range(9):
    for r in range(4):
        samples = []
        for j in range(25):
            reduced = node_means.copy()
            reduced[k] += (chain_means[k, r]-blocks[k, r, j]) / (4*24)
            samples.append(contrasts(reduced))
        var_batch += jk(samples)
for name, est, group, batch in zip(("plain", "integrated"), full, np.sqrt(var_group), np.sqrt(var_batch)):
    print(f"{name}\t{est:.10f}\t{group:.10f}\t{batch:.10f}")

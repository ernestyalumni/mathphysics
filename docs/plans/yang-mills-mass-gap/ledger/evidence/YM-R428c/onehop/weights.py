"""L2b. Freeze the old integer Poisson weights and the zero last weight."""
from pathlib import Path
from hashlib import sha256
from struct import pack
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"isostep"))
from prepare import BETAS, Q, poisson, check


def main():
    folder = Path(sys.argv[1])
    data = [poisson(b) for b in BETAS]
    old = b"".join(pack("<81q", *row) for row in data)
    for name in ("input.bin", "alternate.bin"):
        b = (folder/name).read_bytes()
        check(sha256(b).hexdigest() ==
              "0fc15c6460e8015e9280d9433299e9376493b88054ca77e1ec7c592cbc2861b4"
              and b[-len(old):] == old, name)
    payload = b"".join(pack("<82q", *row, 0) for row in data)
    check(len(payload) == 6560 and all(sum(r) <= Q for r in data), "weights")
    with open("weights.bin", "xb") as f:
        f.write(payload)
    for r, n, m, c, h, z in [(24, 30388, 99784, 200, 270, 25000),
                             (28, 99784, 294741, 270, 380, 30000),
                             (32, 294741, 798849, 400, 560, 40000)]:
        # Preserve one extra grid unit for propagation of matrix errors.
        check(96*81*c < Q and 4*(c-97)**2 >= n and 4*(h-97)**2 >= m,
              ("rounding", r))
        check(4*46**2 >= 8168 and 80*c+81*(2+46)+8 <= z, ("Z", r))
        check(48*(Q+80*c+h)**2 < 2**127 and (Q+96)*(Q+81*c) < 2**127,
              ("width", r))
    print("L1a weights and L2b grid budgets checked", sha256(payload).hexdigest())


if __name__ == "__main__":
    main()

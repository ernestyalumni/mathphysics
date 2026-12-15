"""L4e. Use Kimi L4d metadata and multipliers with a local Qwen parity reducer."""
from pathlib import Path
from hashlib import sha256
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
from other import load_words, load_groups, make_bounds, signature_b_values, BLOCK_BYTES
from other_bounds import BETA
from core import signbit, envelope, tails, contraction


def require(flag, reason):
    if not flag:
        raise ValueError(reason)


def geometry(path, info):
    words, degrees, maxima, keys = load_words(path)
    signatures = []
    groups, _ = load_groups(info, words, degrees, maxima, keys, signatures, {})
    for h in range(3):
        for v in range(2):
            face = []
            for e in range(12):
                i = e//4
                shift = (h-i-1) % 3
                face.append(int(i != h and (e >> shift) & 1 == v))
            require(sum(face) == 4 and signbit(face) == 1, "face sign")
    marks = []
    for word in words:
        js = [(word >> (4*t)) & 15 for t in range(12)]
        parity = signbit(js)
        require(parity == (js[6]+js[7]+js[9]+js[10]) % 2, "two gauges")
        marks.append(parity)
    output = []
    for group in groups:
        if group.degree > 16:
            continue
        tag = {marks[i] for i in group.ids}
        require(len(tag) == 1 and group.cap <= 4, "constant sign")
        output.append((tag.pop(), len(group.ids), group.sig))
    require(len(output) == 89 and sum(t[1] for t in output) == 1922, "word count")
    return signatures, output


def departures(path):
    with open(path, "rb") as f:
        check = sha256()
        for _ in range(89):
            block = f.read(BLOCK_BYTES)
            check.update(block)
            require(len(block) == BLOCK_BYTES and not any(block[:32*5]), "empty prefix")
            values = []
            for k in range(1, 82):
                u = 32*k
                F = int.from_bytes(block[u:u+16], "little")
                O = int.from_bytes(block[u+16:u+32], "little")
                require(F <= O <= 48*F, "squares")
                values.append(O)
            yield values
        require(not f.read(1) and check.hexdigest() ==
                "b7196ff18b8af40266d3d4f7a6453e4852d18c9447c90031ee2c111569e74d88", "L4a")


def main(path, info, data):
    sig, active = geometry(path, info)
    raw = list(departures(data))
    survival = [tails(s) for s in BETA]
    with open("other-split.txt", "x") as out:
        for i, bounds in enumerate(make_bounds()):
            b = signature_b_values(bounds, sig)
            mass = [0, 0]
            sums = [[0]*81 for _ in range(2)]
            for (r, n, h), col in zip(active, raw):
                weight = n*b[h]**2
                mass[r] += weight
                for k, val in enumerate(col):
                    sums[r][k] += val*weight
            vectors = []
            for r in [0, 1]:
                print(i, r, mass[r], *sums[r], file=out)
                vectors.append(envelope(mass[r], sums[r]))
            for j, (T, end) in enumerate(survival[:i+2]):
                print(i, j, *contraction(vectors, T, end))


if __name__ == "__main__":
    main(*sys.argv[1:])

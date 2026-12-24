"""groups.py: the group of Section 4 of the text and the group `sheetGroup` of the Lean files.

Both are extensions of Gamma = Z6 x Z12 x Z2^3 by SU(2)^36.  In both the lifts S, T, q1, q3, q4 of the generators act on SU(2)^36
by the same translations of the 36 copies.  Such an extension is fixed by the relations between the lifts: the powers
S^6, T^12, q1^2, q3^2, q4^2 and the ten commutators, each a list of 36 signs.  This script computes these lists

* for the text: from explicit matrices on C^36 x C^2 x C^2 (the SU(2) factor left out), with sigma matrices or with
  quaternion units for the q;
* for Lean: from the product formula `Phi_mul` with the cocycle `om`,
and compares them.
"""
import itertools
import numpy as np

COPIES = [(a, b) for a in range(6) for b in range(6)]
IDX = {c: i for i, c in enumerate(COPIES)}
GEN = ["S", "T", "q1", "q3", "q4"]
ORDER = {"S": 6, "T": 12, "q1": 2, "q3": 2, "q4": 2}


def text_generators(kind):
    one = np.eye(2)
    if kind == "sigma":
        a, b = np.array([[1, 0], [0, -1]], complex), np.array([[0, 1], [1, 0]], complex)
    else:
        a, b = np.array([[1j, 0], [0, -1j]]), np.array([[0, 1], [-1, 0]], complex)
    q1, q2, q3, q4 = np.kron(a, one), np.kron(b, one), np.kron(one, a), np.kron(one, b)
    def block(f):
        m = np.zeros((144, 144), complex)
        for c in COPIES:
            d, x = f(c)
            i, j = 4 * IDX[d], 4 * IDX[c]
            m[i:i+4, j:j+4] = x
        return m
    e = np.eye(4)
    return {
        "S": block(lambda c: (((c[0] + 1) % 6, c[1]), e)),
        "T": block(lambda c: ((c[0], (c[1] + 1) % 6), q2 if c[1] == 5 else e)),
        "q1": block(lambda c: (c, q1)), "q3": block(lambda c: (c, q3)), "q4": block(lambda c: (c, q4)),
    }


def signs_of(m):
    """The 36 signs of a matrix that is a sign in every copy, else None."""
    out = []
    for i in range(36):
        x = m[4*i:4*i+4, 4*i:4*i+4]
        s = x[0, 0].real
        if abs(abs(s) - 1) > 1e-9 or np.abs(x - s * np.eye(4)).max() > 1e-9:
            return None
        out.append(int(round(s)))
    if np.abs(m - np.kron(np.diag(out), np.eye(4))).max() > 1e-9:
        return None
    return tuple(out)


def text_relations(kind):
    g = text_generators(kind)
    inv = {k: v.conj().T for k, v in g.items()}
    r = {k + "^" + str(n): signs_of(np.linalg.matrix_power(g[k], n)) for k, n in ORDER.items()}
    for a, b in itertools.combinations(GEN, 2):
        r["[%s,%s]" % (a, b)] = signs_of(g[a] @ g[b] @ inv[a] @ inv[b])
    return r


# --- the Lean side: elements (x, z), x in Comp, z = 36 exponents of signs
def dig(a): return (a // 6) % 2
def carry(a, b): return (dig((a + b) % 12) - dig(a)) % 2
MOD = (6, 12, 2, 2, 2)
def add(x, y): return tuple((a + b) % m for a, b, m in zip(x, y, MOD))
def om(x, y, c): return (x[2] * carry((c[1] - (x[1] + y[1])) % 6, y[1]) + x[4] * y[3]) % 2
def mul(p, q):
    (x, u), (y, v) = p, q
    w = tuple((om(x, y, c) + u[IDX[c]] + v[IDX[((c[0] - x[0]) % 6, (c[1] - x[1]) % 6)]]) % 2 for c in COPIES)
    return add(x, y), w
UNIT = (0,) * 36
def power(p, n):
    r = ((0, 0, 0, 0, 0), UNIT)
    for _ in range(n):
        r = mul(r, p)
    return r
def lean_relations():
    e = {k: (tuple(1 if i == j else 0 for i in range(5)), UNIT) for j, k in enumerate(GEN)}
    one = ((0,) * 5, UNIT)
    def sg(p):
        assert p[0] == (0,) * 5
        return tuple(1 - 2 * z for z in p[1])
    r = {k + "^" + str(n): sg(power(e[k], n)) for k, n in ORDER.items()}
    inv = {k: power(e[k], 2 * ORDER[k] - 1) for k in GEN}
    for k in GEN:
        assert mul(e[k], inv[k]) == one or mul(e[k], inv[k])[0] == (0,) * 5
        # correct the inverse by the signs that are left
        z = mul(e[k], inv[k])[1]
        inv[k] = mul(inv[k], ((0,) * 5, tuple(z[IDX[((c[0] + e[k][0][0]) % 6, (c[1] + e[k][0][1]) % 6)]] for c in COPIES)))
        assert mul(e[k], inv[k]) == one, k
    for a, b in itertools.combinations(GEN, 2):
        r["[%s,%s]" % (a, b)] = sg(mul(mul(mul(e[a], e[b]), inv[a]), inv[b]))
    return r


def short(s):
    if s is None: return "not a sign in every copy"
    if set(s) == {1}: return "+1"
    if set(s) == {-1}: return "-1"
    rows = sorted({c[1] for c in COPIES if s[IDX[c]] == -1})
    ok = all((s[IDX[c]] == -1) == (c[1] in rows) for c in COPIES)
    return "-1 on the copies with c2 in %s" % rows if ok else str(s)


lean = lean_relations()
for kind in ("sigma", "quaternion"):
    t = text_relations(kind)
    same = [k for k in lean if t[k] == lean[k]]
    print("text with %s matrices: %d of %d relations agree with Lean" % (kind, len(same), len(lean)))
    for k in lean:
        print("  %-8s text %-38s Lean %-38s %s" % (k, short(t[k]), short(lean[k]), "same" if t[k] == lean[k] else "DIFFERENT"))

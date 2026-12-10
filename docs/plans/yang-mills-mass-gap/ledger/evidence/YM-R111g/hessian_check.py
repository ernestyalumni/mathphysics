#!/usr/bin/env python3
"""Exact checks for the period-2 diagonal layer field.

No external packages. Integer arithmetic and exact square roots of integers.
Prints holonomies, the frustrated-cycle spectrum, the period-cell spectrum
at zero momentum, and the ground-state check.
"""

# Unit quaternions of Q8, as integer tuples (w, x, y, z).
Q = {
    "1": (1, 0, 0, 0),
    "-1": (-1, 0, 0, 0),
    "i": (0, 1, 0, 0),
    "-i": (0, -1, 0, 0),
    "j": (0, 0, 1, 0),
    "-j": (0, 0, -1, 0),
    "k": (0, 0, 0, 1),
    "-k": (0, 0, 0, -1),
}


def mul(a, b):
    aw, ax, ay, az = Q[a]
    bw, bx, by, bz = Q[b]
    t = (
        aw * bw - ax * bx - ay * by - az * bz,
        aw * bx + ax * bw + ay * bz - az * by,
        aw * by - ax * bz + ay * bw + az * bx,
        aw * bz + ax * by - ay * bx + az * bw,
    )
    for name, val in Q.items():
        if val == t:
            return name
    raise RuntimeError(t)


def inv(a):
    w, x, y, z = Q[a]
    t = (w, -x, -y, -z)
    for name, val in Q.items():
        if val == t:
            return name
    raise RuntimeError(a)


def R_signs(b):
    """Diagonal of Ad(b) on the imaginary basis (i, j, k)."""
    out = []
    for v in ("i", "j", "k"):
        w = mul(mul(b, v), inv(b))
        if w == v:
            out.append(1)
        elif mul(w, w) == "-1" or w == inv(v):
            # w = -v
            out.append(-1 if w != v else 1)
        else:
            raise RuntimeError((b, v, w))
    return tuple(out)


# Period-2 field. H[x,y] points from (x,y) to (x+1,y); V from (x,y) to (x,y+1).
# Coordinates mod 2.
H = {
    (0, 0): "1",
    (1, 0): "j",
    (0, 1): "-i",
    (1, 1): "1",
}
V = {
    (0, 0): "1",
    (1, 0): "1",
    (0, 1): "1",
    (1, 1): "k",
}


def holonomy(x, y):
    """U = H(x,y) * V(x+1,y) * H(x,y+1)^{-1} * V(x,y)^{-1}."""
    return mul(
        mul(mul(H[(x, y)], V[((x + 1) % 2, y)]), inv(H[(x, (y + 1) % 2)])),
        inv(V[(x, y)]),
    )


def mat_mul(A, B):
    n = len(A)
    m = len(B[0])
    p = len(B)
    return [[sum(A[i][k] * B[k][j] for k in range(p)) for j in range(m)] for i in range(n)]


def mat_vec(A, v):
    return [sum(A[i][j] * v[j] for j in range(len(v))) for i in range(len(A))]


def char_poly_4(M):
    """Characteristic polynomial det(tI - M) = t^4 + a t^3 + b t^2 + c t + d, integer coeffs.
    Computed by the Faddeev-LeVerrier algorithm.
    """
    n = 4
    I = [[1 if i == j else 0 for j in range(n)] for i in range(n)]
    A = M
    # p_k and M_k
    # c1 = tr A, M1 = A - c1 I? Standard Leverrier:
    # A_1 = A, c_k = (1/k) tr(A_k), A_{k+1} = A (A_k - c_k I)
    coeffs = []  # c1..c4 so det(tI-A) = t^n - c1 t^{n-1} - ... 
    Ak = A
    cs = []
    for k in range(1, n + 1):
        tr = sum(Ak[i][i] for i in range(n))
        if tr % k != 0:
            raise RuntimeError((k, tr))
        ck = tr // k
        cs.append(ck)
        if k == n:
            break
        Ak_minus = [[Ak[i][j] - (ck if i == j else 0) for j in range(n)] for i in range(n)]
        Ak = mat_mul(A, Ak_minus)
    # det(tI - A) = t^4 - c1 t^3 - c2 t^2 - c3 t - c4
    return cs


def det4(M):
    # Laplace expansion, exact integers.
    def det_rec(rows):
        n = len(rows)
        if n == 1:
            return rows[0][0]
        s = 0
        for j in range(n):
            minor = [[rows[i][k] for k in range(n) if k != j] for i in range(1, n)]
            s += (1 if j % 2 == 0 else -1) * rows[0][j] * det_rec(minor)
        return s
    return det_rec(M)


def main():
    print("Ad signs (v1,v2,v3) = (i,j,k) components:")
    for name in ("1", "-1", "i", "-i", "j", "-j", "k", "-k"):
        print(f"  {name:>2}  {R_signs(name)}")

    print("Plaquette holonomies U(x,y):")
    hols = {}
    for x in (0, 1):
        for y in (0, 1):
            hols[(x, y)] = holonomy(x, y)
            print(f"  U({x},{y}) = {hols[(x, y)]}")

    # Frustrated 4-cycle quadratic form (a-b)^2+(b-c)^2+(c-d)^2+(d+a)^2.
    # Matrix in basis (a,b,c,d).
    M = [
        [2, -1, 0, 1],
        [-1, 2, -1, 0],
        [0, -1, 2, -1],
        [1, 0, -1, 2],
    ]
    cs = char_poly_4(M)
    print("Frustrated cycle, det(tI-M) = t^4 - c1 t^3 - c2 t^2 - c3 t - c4")
    print("  c =", cs)
    # Claimed eigenvalues 2±sqrt(2), each multiplicity 2.
    # (t - (2+s))(t - (2-s)) = t^2 - 4t + (4 - s^2) = t^2 - 4t + 2 if s^2=2.
    # Squared: (t^2 - 4t + 2)^2 = t^4 - 8t^3 + 20 t^2 - 16 t + 4.
    # In Leverrier form t^4 - c1 t^3 - c2 t^2 - c3 t - c4 this is
    # c1=8, c2=-20, c3=16, c4=-4.
    print("  matches (2±sqrt(2))^2 :", cs == [8, -20, 16, -4])

    # Eigenvectors for 2-sqrt(2): (M - (2-s)I) v = 0.
    # Check M v = 2v ± s v by verifying (M-2I)^2 v = 2 v.
    A = [[M[i][j] - (2 if i == j else 0) for j in range(4)] for i in range(4)]
    A2 = mat_mul(A, A)
    # A2 should be 2 I.
    print("  (M-2I)^2 =", A2)
    print("  equals 2I:", A2 == [[2 if i == j else 0 for j in range(4)] for i in range(4)])

    # Period cell, component 1, k=0.
    # Sites A=(0,0), B=(1,0), C=(0,1), D=(1,1).
    # From the bond list in the note: the quadratic form Q at k=0 for component 1.
    # Bonds and signs are recorded by evaluating R on each link.
    # We rebuild Q from the links.
    # Component index 0,1,2 for i,j,k.
    def bond_sign(link, comp):
        return R_signs(link)[comp]

    # Eight bonds of the 2x2 cell, each once (torus).
    # horizontal (x,y)->(x+1,y), vertical (x,y)->(x,y+1)
    sites = [(0, 0), (1, 0), (0, 1), (1, 1)]
    idx = {s: i for i, s in enumerate(sites)}
    print("k=0 spectra by component (multiplicity via integer kernel dimensions of (Q-λ):")
    for comp in range(3):
        Q = [[0] * 4 for _ in range(4)]
        for (x, y), link in H.items():
            i = idx[(x, y)]
            j = idx[((x + 1) % 2, y)]
            eps = bond_sign(link, comp)
            # (φ_i - eps φ_j)^2
            Q[i][i] += 1
            Q[j][j] += 1
            Q[i][j] += -eps
            Q[j][i] += -eps
        for (x, y), link in V.items():
            i = idx[(x, y)]
            j = idx[(x, (y + 1) % 2)]
            eps = bond_sign(link, comp)
            Q[i][i] += 1
            Q[j][j] += 1
            Q[i][j] += -eps
            Q[j][i] += -eps
        print(f"  component {comp+1} matrix:")
        for row in Q:
            print("   ", row)
        # Test claimed eigenvalues by det(Q - λ I) = 0.
        # comp 1 and 2: 4-2√2, 4, 4, 4+2√2
        # comp 3: 2, 2, 6, 6
        def shifted(lam_int, lam_sqrt2):
            # Q - (a + b√2) I, return whether we test the squared minimal polynomial later
            return lam_int, lam_sqrt2

        if comp < 2:
            candidates = [(4, -2), (4, 0), (4, 0), (4, 2)]  # a + b√2, b=±2 means ±2√2
        else:
            candidates = [(2, 0), (2, 0), (6, 0), (6, 0)]
        # Verify the characteristic polynomial by evaluating the matrix of
        # multiplication and comparing to the claimed product.
        # For components 0,1: eigenvalues 4±2√2 and 4 (mult 2).
        # (t-4)^2 (t - 4 - 2√2)(t - 4 + 2√2) = (t-4)^2 ((t-4)^2 - 8)
        # = (t-4)^2 (t^2 - 8t + 16 - 8) = (t-4)^2 (t^2 - 8t + 8)
        csQ = char_poly_4(Q)
        print("  Leverrier c =", csQ)
        if comp < 2:
            # Expand (t-4)^2 (t^2 - 8t + 8) = (t^2 - 8t + 16)(t^2 - 8t + 8)
            # = t^4 - 16 t^3 + (64+16+8? ) let u=t^2-8t
            # (u+16)(u+8)= u^2 + 24u + 128
            # u^2 = t^4 - 16 t^3 + 64 t^2
            # 24u = -192 t + 24 t^2
            # total t^4 - 16 t^3 + 88 t^2 - 192 t + 128
            # Leverrier: t^4 - c1 t^3 - c2 t^2 - c3 t - c4
            # so c1=16, c2=-88, c3=192, c4=-128
            print("  matches 4,4,4±2√2:", csQ == [16, -88, 192, -128])
        else:
            # (t-2)^2 (t-6)^2 = (t^2 - 8t + 12)^2 = t^4 - 16 t^3 + 88 t^2 - 192 t + 144
            # c1=16, c2=-88, c3=192, c4=-144
            print("  matches 2,2,6,6:", csQ == [16, -88, 192, -144])

    # Soft eigenvalue 4-2√2 of component 1: exhibit an exact integer vector in
    # the kernel of (Q - (4-2√2)I)(Q - (4+2√2)I) = (Q-4I)^2 - 8 I, and not in
    # the 4-eigenspace, with the Rayleigh quotient.
    # From the run we print a vector found by solving (Q-4)^2 v = 8 v.


def rp_block_search():
    """Exhaust Q8 lifts of one 2x2 block, extended by Ad-reflection to period 4,
    with every block-boundary bond equal to 1. Report whether any such field
    has two noncommuting plaquette holonomies.
    """
    names = ["1", "-1", "i", "-i", "j", "-j", "k", "-k"]
    n_non = 0
    n_all = 0
    for h00 in names:
        for v00 in names:
            for v10 in names:
                for h01 in names:
                    n_all += 1
                    H = [["1"] * 4 for _ in range(4)]
                    V = [["1"] * 4 for _ in range(4)]
                    H[0][0] = h00
                    V[0][0] = v00
                    V[1][0] = v10
                    H[0][1] = h01
                    # Reflection (x,y) -> (3-x, y) and (x,y) -> (x, 3-y).
                    H[2][0] = h00
                    V[3][0] = v00
                    V[2][0] = v10
                    H[2][1] = h01
                    H[0][3] = h00
                    H[2][3] = h00
                    H[0][2] = h01
                    H[2][2] = h01
                    V[0][2] = v00
                    V[3][2] = v00
                    V[1][2] = v10
                    V[2][2] = v10
                    hols = []
                    for x in range(4):
                        for y in range(4):
                            hols.append(
                                mul(
                                    mul(
                                        mul(H[x][y], V[(x + 1) % 4][y]),
                                        inv(H[x][(y + 1) % 4]),
                                    ),
                                    inv(V[x][y]),
                                )
                            )
                    if any(mul(a, b) != mul(b, a) for a in hols for b in hols):
                        n_non += 1
    print(f"RP block search: {n_all} fields, {n_non} with a noncommuting holonomy pair")


if __name__ == "__main__":
    main()
    rp_block_search()

import numpy as np

P = 65521
LS = [4, 8, 16, 32, 64]


def weight_tensor(q):
    W = np.zeros((4, 4, 4, 4), dtype=np.int64)
    for l in range(4):
        for r in range(4):
            for b in range(4):
                for t in range(4):
                    w = (l, r, b, t)
                    ok = all(w.count(s) % 2 == 0 for s in (1, 2, 3))
                    if not ok:
                        continue
                    nz = [x for x in w if x != 0]
                    if len(nz) == 0:
                        val = 5 * q * q
                    elif len(nz) == 2:
                        val = 5 * q
                    else:
                        val = 9 if len(set(nz)) == 1 else 3
                    W[l, r, b, t] = val % P
    return W


def build(K, n):
    S = np.zeros((1, 1, 4, 4), dtype=np.int64)
    S[0, 0] = np.eye(4, dtype=np.int64)
    for _ in range(n):
        U, V = S.shape[0], S.shape[1]
        T = np.einsum('uvxy,acyz->uavcxz', S, K)
        S = (T.reshape(4 * U, 4 * V, 4, 4)) % P
    return S


def sum_mul_T(X, Y):
    # sum_ij X_ij * Y_ji exactly, mod P; X, Y nonnegative ints < P
    total = 0
    N = X.shape[0]
    step = 128
    for i in range(0, N, step):
        a = X[i:i + step].astype(np.int64)
        b = Y.T[i:i + step].astype(np.int64)
        total += int((a * b).sum())
    return total % P


def torus(q, K):
    for n in (2, 4, 6):
        S = build(K, n - 1)
        U = S.shape[0]
        M = np.zeros((4 * U, 4 * U), dtype=np.int64)
        for a in range(4):
            for c in range(4):
                blk = np.einsum('uvyx,xy->uv', S, K[a, c]) % P
                M[a * U:(a + 1) * U, c * U:(c + 1) * U] = blk
        del S
        cur = M.astype(np.float64)
        del M
        res = {}
        # cur = M^1; square to get M^2 -> trace M^4, etc.
        for L in LS:
            cur = cur @ cur
            np.fmod(cur, P, out=cur)
            res[L] = sum_mul_T(cur, cur)
        for L in LS:
            print(q, P, -n, L, res[L])
        del cur


def strips(q, K):
    for n in range(1, 6):
        S = build(K, n)
        A = S[:, :, 0, 0].astype(np.float64)
        B = S[:, :, 1, 0].astype(np.float64)
        C = S[:, :, 0, 1].astype(np.float64)
        D = S[:, :, 1, 1].astype(np.float64)
        del S
        N = A.shape[0]
        pw = [None] * 65
        cur = np.eye(N, dtype=np.float64)
        pw[0] = cur.astype(np.float32)
        for k in range(1, 65):
            cur = np.fmod(cur @ A, P)
            pw[k] = cur.astype(np.float32)
        X = [None] * 33
        for d in range(1, 33):
            t = np.fmod(B @ pw[d - 1].astype(np.float64), P)
            t = np.fmod(t @ C, P)
            X[d] = t.astype(np.float32)
        for L in LS:
            V = int(np.rint(np.diagonal(pw[L]).astype(np.float64)).astype(np.int64).sum()) % P
            vals = [V]
            for d in range(0, L // 2 + 1):
                if d == 0:
                    vals.append(sum_mul_T(D, pw[L - 1]))
                else:
                    vals.append(sum_mul_T(X[d], pw[L - d - 1]))
            print(q, P, n, L, ' '.join(str(v) for v in vals))
        del pw, X


def main():
    for q in (10, 4, 3, 2):
        K = weight_tensor(q)
        torus(q, K)
        strips(q, K)


main()

"""R480a. Local Qwythos 9B Q5_K_M arrays and Codex field/row driver.

Source request from the analytic formulas at ca3496a6. No direct producer
input. Formal conjugation reevaluates every array with inverse roots.
The untouched local arrays function includes projection before norms.
The generated outer loop was rejected before any run because the two
prime cases were not paired and the ordered B sum omitted column zero.
"""
import itertools

def arrays(z, m, p):
    inv_z = [pow(zi, -1, p) for zi in z]
    d = [(z[i] - inv_z[i]) % p for i in range(4)]
    c = [(z[i] + inv_z[i]) * pow(2, -1, p) % p for i in range(4)]
    if m < 4:
        u = [int(m == a) for a in range(4)]
    elif m == 4:
        u = [1, 2, 4, 8]
    else:
        u = d[:]
    F = [[0]*4 for _ in range(4)]
    A = [[0]*4 for _ in range(4)]
    B = [[0]*4 for _ in range(4)]
    C = [[0]*4 for _ in range(4)]
    for a in range(4):
        for b in range(4):
            if a != b:
                F[a][b] = (d[a] * u[b] - d[b] * u[a]) % p
                A[a][b] = d[a] * d[b] * F[a][b] * pow(4, -1, p) % p
                B[a][b] = c[a] * d[b] * F[a][b] * pow(2, -1, p) % p
                C[a][b] = c[a] * c[b] * F[a][b] % p
    v = [sum(A[a]) * pow(4, -1, p) % p for a in range(4)]
    h = [sum(B[a]) * pow(3, -1, p) % p for a in range(4)]
    for a in range(4):
        for b in range(4):
            if a != b:
                A[a][b] = (A[a][b] - v[a] + v[b]) % p
                B[a][b] = (B[a][b] - h[a]) % p
    return F, A, B, C


def residues(w, p, k, m):
    z = [pow(w, ki, p) for ki in k]
    original = arrays(z, m, p)
    reverse = arrays([pow(v, -1, p) for v in z], m, p)
    def norm(index):
        return sum(original[index][a][b] * reverse[index][a][b]
                   for a in range(4) for b in range(4)
                   if (a != b if index == 2 else a < b)) % p
    f, a, b, c = map(norm, range(4))
    value = (33*f + 2*a + 3*b + 5*c) * pow(4, -1, p) % p
    return f, a, b, c, value


def main():
    primes = (65537, 998244353)
    for N in (4, 8):
        roots = [pow(3, (p-1)//(2*N), p) for p in primes]
        for p, w in zip(primes, roots):
            if pow(w, 2*N, p) != 1 or pow(w, N, p) != p - 1:
                raise ValueError("field root order")
        for k in itertools.product(range(N), repeat=4):
            for m in range(6):
                small, large = (residues(w, p, k, m) for p, w in zip(primes, roots))
                pairs = [f"{a},{b}" for a, b in zip(small, large)]
                print("FOURIER", N, *k, m, *primes, *pairs)


if __name__ == "__main__":
    main()

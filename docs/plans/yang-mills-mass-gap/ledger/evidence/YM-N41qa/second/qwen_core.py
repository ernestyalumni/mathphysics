from math import gcd

def signed_crt(residues, moduli):
    if len(residues) != len(moduli):
        raise ValueError("lengths must match")
    if not residues:
        raise ValueError("empty input")
    for m in moduli:
        if m <= 1:
            raise ValueError("modulus must be > 1")
    M = 1
    for m in moduli:
        if gcd(M, m) != 1:
            raise ValueError("moduli not coprime")
        M *= m
    x = 0
    prod = 1
    for r, m in zip(residues, moduli):
        inv = pow(prod, -1, m)
        x = (x + prod * ((r % m) * inv % m)) % M
        prod = (prod * m) % M
    half = M >> 1
    if x > half:
        x -= M
    return x

def sparse_product(A, B, p):
    out = {}
    for ar, ac, an, ad in A:
        for br, bc, bn, bd in B:
            if ac != br:
                continue
            if bd % p == 0:
                raise ValueError("denominator divisible by p")
            if ad % p == 0:
                raise ValueError("denominator divisible by p")
            num = (an * bn) % p
            den = (ad * bd) % p
            val = (num * pow(den, -1, p)) % p
            key = (ar, bc)
            if val != 0:
                out[key] = (out.get(key, 0) + val) % p
    return {k: v for k, v in out.items() if v != 0}

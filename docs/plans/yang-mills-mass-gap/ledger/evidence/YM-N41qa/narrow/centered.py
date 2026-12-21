"""Qwen 9B factored body with Codex import and signed tie adapter."""
import math


def signed_crt(residues, moduli):
    if len(residues) != len(moduli):
        raise ValueError("Lists must have equal length")
    if not residues or not moduli:
        raise ValueError("Input lists must be nonempty")
    for m in moduli:
        if m <= 1:
            raise ValueError("Modulus must be greater than 1")
    for i in range(len(moduli) - 1):
        if math.gcd(moduli[i], moduli[i + 1]) != 1:
            raise ValueError("Moduli must be pairwise coprime")
    M = 1
    for m in moduli:
        M *= m
    x = 0
    for r, m in zip(residues, moduli):
        Mi = M // m
        inv = pow(Mi, -1, m)
        x += r * Mi * inv
    x %= M
    if x > M // 2:
        x -= M
    return x


def centered_crt(residues, moduli):
    """Return the unique x satisfying the congruences and -M <= 2*x < M."""
    x = signed_crt(residues, moduli)
    if x > 0 and 2*x == math.prod(moduli):
        return -x
    return x

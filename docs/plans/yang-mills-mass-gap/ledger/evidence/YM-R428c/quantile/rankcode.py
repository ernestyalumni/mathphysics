# First complete pair of functions from local Qwen on the Mac.
def minimum_rank(counts, weights, allowed):
    total = sum(counts)
    removed = 0
    for i in range(len(counts) - 1, -1, -1):
        can_remove = min(counts[i], allowed // weights[i])
        removed += can_remove
        allowed -= can_remove * weights[i]
        if can_remove == counts[i]:
            continue
        break
    return total - removed

def invert_crt(residues, primes):
    x = residues[0]
    m = primes[0]
    for i in range(1, len(residues)):
        p = primes[i]
        r = residues[i]
        inv = pow(m, -1, p)
        t = ((r - x) * inv) % p
        x = x + m * t
        m = m * p
    return x

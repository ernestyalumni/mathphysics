def dot_gaussian(pairs, p):
    if not pairs: return (0, 0)
    r, i = 0, 0
    for (ar, ai), (br, bi) in pairs:
        r += ar * br - ai * bi
        i += ar * bi + ai * br
    return (r % p, i % p)

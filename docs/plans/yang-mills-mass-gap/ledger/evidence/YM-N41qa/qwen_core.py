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

def sparse_product(A, B, p):
    if not A or not B:
        raise ValueError("Input lists must be nonempty")
    for denom, num in A:
        if denom % p == 0:
            raise ValueError("Denominator divisible by p")
    for denom, num in B:
        if denom % p == 0:
            raise ValueError("Denominator divisible by p")
    B_dict = {}
    for row, col, num, denom in B:
        key = (row, col)
        if key in B_dict:
            B_dict[key] = (B_dict[key][0] + num) % denom
        else:
            B_dict[key] = (num, denom)
    result = {}
    for row, col, num, denom in A:
        if num == 0:
            continue
        for b_row, b_col, b_num, b_denom in B_dict.items():
            if b_row == col:
                new_num = (num * b_num) % (denom * b_denom)
                new_denom = denom * b_denom
                key = (row, b_col)
                if key in result:
                    result[key] = (result[key][0] + new_num) % new_denom
                else:
                    result[key] = (new_num, new_denom)
    final = {}
    for key, (num, denom) in result.items():
        if num == 0:
            continue
        g = math.gcd(num, denom)
        num //= g
        denom //= g
        if num < 0:
            num += p
        if num == p:
            num = 0
        final[key] = num
    return final

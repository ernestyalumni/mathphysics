# Independent offline Qwen implementation. First complete function, unedited.
def counts(costs, m, D):
    def poly_mul(a, b, D):
        result = [0] * D
        for i in range(len(a)):
            if a[i] == 0:
                continue
            for j in range(len(b)):
                if i + j >= D:
                    break
                result[i + j] += a[i] * b[j]
        return result

    def poly_pow(base, exp, D):
        result = [0] * D
        result[0] = 1
        while exp > 0:
            if exp % 2 == 1:
                result = poly_mul(result, base, D)
            exp //= 2
            if exp > 0:
                base = poly_mul(base, base, D)
        return result

    # Build base polynomials
    base1 = [0] * D
    base2 = [0] * D
    for n, c in enumerate(costs):
        if c >= D:
            continue
        coeff = (n + 1) * (n + 1)
        base1[c] += coeff
        if n % 2 == 1:
            base2[c] -= coeff
        else:
            base2[c] += coeff

    q1 = poly_pow(base1, m, D)
    q2 = poly_pow(base2, m, D)

    even_sum = 0
    odd_sum = 0
    for d in range(D):
        even_sum += (q1[d] + q2[d]) // 2
        odd_sum += (q1[d] - q2[d]) // 2

    return (even_sum, odd_sum)

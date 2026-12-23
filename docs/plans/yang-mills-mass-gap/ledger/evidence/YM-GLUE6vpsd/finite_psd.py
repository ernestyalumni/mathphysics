#!/usr/bin/env python3
"""Bounded exact finite exterior-covariance certificate (GLUE6v)."""
import argparse
import hashlib
import json
import math
import sys
from fractions import Fraction
from pathlib import Path

F = Fraction
ZERO = F(0)
ONE = F(1)
MAX_BYTES = 1024 * 1024
MAX_CASES = 64
MAX_CERTIFICATE_CASE_BYTES = 256 * 1024
MAX_SOURCE = 16
MAX_SHELL = 32
MAX_EXTERIOR = 16
MAX_DIM = 12
MAX_POLY_DEGREE = MAX_DIM + 1
MAX_INPUT_BITS = 128
MAX_BITS = 32768
MAX_SEARCH_STEPS = 256
INPUT_SCHEMA = 'glue6v-finite-psd-input-v1'
OUTPUT_SCHEMA = 'glue6v-finite-psd-certificate-v1'


class Invalid(ValueError):
    pass


class Unresolved(RuntimeError):
    pass


def bounded(x):
    if isinstance(x, int):
        bits = x.bit_length()
    else:
        bits = max(x.numerator.bit_length(), x.denominator.bit_length())
    if bits > MAX_BITS:
        raise Unresolved('intermediate rational/integer bit cap')
    return x


def rational(s):
    if not isinstance(s, str):
        raise Invalid('rational must be a string')
    if len(s) > 90:
        raise Unresolved('input rational bit cap')
    try:
        x = F(s)
    except (ValueError, ZeroDivisionError) as exc:
        raise Invalid('malformed rational') from exc
    if max(x.numerator.bit_length(), x.denominator.bit_length()) > MAX_INPUT_BITS:
        raise Unresolved('input rational bit cap')
    if str(x) != s:
        raise Invalid('rational must be reduced and canonical')
    return x


def shape(seq, name, maximum):
    if not isinstance(seq, list) or not seq:
        raise Invalid(f'{name} must be a nonempty array')
    if len(seq) > maximum:
        raise Unresolved(f'{name} size cap')
    return seq


def vector(seq, name, maximum):
    return [rational(x) for x in shape(seq, name, maximum)]


def matrix(seq, name, rows, cols):
    result = [vector(row, name, cols) for row in shape(seq, name, rows)]
    if any(len(row) != len(result[0]) for row in result):
        raise Invalid(f'{name} inconsistent row lengths')
    return result


def mass(v, name, strict):
    if any(x < 0 or (strict and x == 0) for x in v) or sum(v) != 1:
        raise Invalid(f'{name} must sum to one and satisfy positivity')


def normalized(case):
    direct = {'p', 'nu'}
    raw = {'density', 'source_weights', 'shell_weights', 'exterior_factors'}
    base = {'id', 'kind', 'q'}
    optional = {'features'}
    keys = set(case)
    if direct <= keys and keys <= base | direct | optional:
        p = matrix(case['p'], 'p', MAX_SHELL, MAX_SOURCE)
        nu = matrix(case['nu'], 'nu', MAX_EXTERIOR, MAX_SHELL)
    elif raw <= keys and keys <= base | raw | optional:
        L = matrix(case['density'], 'density', MAX_SHELL, MAX_SOURCE)
        h = vector(case['source_weights'], 'source_weights', MAX_SOURCE)
        k = vector(case['shell_weights'], 'shell_weights', MAX_SHELL)
        G = matrix(case['exterior_factors'], 'exterior_factors', MAX_EXTERIOR, MAX_SHELL)
        mass(h, 'source weights', True)
        mass(k, 'shell weights', True)
        if len(L) != len(k) or len(L[0]) != len(h) or len(G[0]) != len(k):
            raise Invalid('density/reference/exterior dimension mismatch')
        if any(x <= 0 for row in L for x in row) or any(x < 0 for row in G for x in row):
            raise Invalid('density/exterior factor positivity')
        weighted = [[bounded(x * w) for x, w in zip(row, h)] for row in L]
        z = [bounded(sum(row)) for row in weighted]
        p = [[bounded(x / total) for x in row] for row, total in zip(weighted, z)]
        nu = []
        for row in G:
            w = [bounded(x * y * v) for x, y, v in zip(row, k, z)]
            total = bounded(sum(w))
            if total <= 0:
                raise Invalid('zero exterior partition mass')
            nu.append([bounded(x / total) for x in w])
    else:
        raise Invalid('expected exactly direct p/nu or raw density and weights')
    if len(nu[0]) != len(p):
        raise Invalid('prior shell dimension mismatch')
    for row in p:
        mass(row, 'source conditional mass', True)
    for row in nu:
        mass(row, 'shell prior mass', False)
    n = len(p[0])
    if 'features' in case:
        features = matrix(case['features'], 'features', MAX_SOURCE, MAX_DIM)
        if len(features) != n:
            raise Invalid('feature source dimension mismatch')
        scope = 'declared-features'
    else:
        if n - 1 > MAX_DIM:
            raise Unresolved('full source quotient dimension cap')
        features = [[F(i == j) for j in range(n - 1)] for i in range(n)]
        scope = 'full-source-quotient'
    q = rational(case['q'])
    if q < 0:
        raise Invalid('negative odds bound')
    return {'p': p, 'nu': nu, 'features': features, 'scope': scope, 'q': q}


def dot(a, b):
    return bounded(sum(x * y for x, y in zip(a, b)))


def matvec(A, x):
    return [dot(row, x) for row in A]


def form(A, x):
    return dot(x, matvec(A, x))


def means(weights, rows, d):
    return [dot(weights, [row[i] for row in rows]) for i in range(d)]


def covariance(weights, rows, mean):
    centered = [[bounded(x - v) for x, v in zip(row, mean)] for row in rows]
    d = len(mean)
    return [[bounded(sum(w * row[i] * row[j] for w, row in zip(weights, centered)))
             for j in range(d)] for i in range(d)]


def average_matrices(weights, matrices, d):
    return [[dot(weights, [A[i][j] for A in matrices]) for j in range(d)] for i in range(d)]


def moments(data):
    p, nu, features, q = (data[key] for key in ('p', 'nu', 'features', 'q'))
    d = len(features[0])
    m = [means(w, features, d) for w in p]
    S = [covariance(w, features, v) for w, v in zip(p, m)]
    result = []
    for w in nu:
        ma = means(w, m, d)
        W = average_matrices(w, S, d)
        B = covariance(w, m, ma)
        A = [[bounded(q * W[i][j] - B[i][j]) for j in range(d)] for i in range(d)]
        result.append({'m': ma, 'W': W, 'B': B, 'A': A})
    return result


def unit(n, k):
    return [F(i == k) for i in range(n)]


def psd(A):
    """Positive diagonal Schur elimination, lifting any negative witness."""
    n = len(A)
    block = [row[:] for row in A]
    labels = list(range(n))
    lift = [unit(n, i) for i in labels]
    pivots = []
    while block:
        size = len(block)
        negative = next((i for i in range(size) if block[i][i] < 0), None)
        if negative is not None:
            return pivots, 'negative-diagonal', lift[negative]
        pivot = next((i for i in range(size) if block[i][i] > 0), None)
        if pivot is None:
            for i in range(size):
                for j in range(i + 1, size):
                    if block[i][j]:
                        sign = 1 if block[i][j] < 0 else -1
                        witness = [bounded(x + sign * y) for x, y in zip(lift[i], lift[j])]
                        return pivots, 'zero-diagonal-offdiagonal', witness
            return pivots, 'zero-block', None
        value = block[pivot][pivot]
        pivots.append({'index': labels[pivot], 'value': value})
        remaining = [i for i in range(size) if i != pivot]
        coefficients = [bounded(block[pivot][i] / value) for i in remaining]
        lift = [[bounded(x - coeff * y) for x, y in zip(lift[i], lift[pivot])]
                for i, coeff in zip(remaining, coefficients)]
        block = [[bounded(block[i][j] - coeff * block[pivot][j]) for j in remaining]
                 for i, coeff in zip(remaining, coefficients)]
        labels = [labels[i] for i in remaining]
    return pivots, 'zero-block', None


def rref(A, ncols):
    block = [row[:] for row in A]
    pivots = []
    k = 0
    for j in range(ncols):
        pivot = next((i for i in range(k, len(block)) if block[i][j]), None)
        if pivot is None:
            continue
        block[k], block[pivot] = block[pivot], block[k]
        value = block[k][j]
        block[k] = [bounded(x / value) for x in block[k]]
        for i in range(len(block)):
            if i != k and block[i][j]:
                value = block[i][j]
                block[i] = [bounded(x - value * y) for x, y in zip(block[i], block[k])]
        pivots.append(j)
        k += 1
        if k == len(block):
            break
    return block, pivots


def kernel_complement(A, B):
    n = len(A)
    rows, pivots = rref(A + B, n)
    kernel = []
    for j in range(n):
        if j not in pivots:
            v = unit(n, j)
            for i, k in enumerate(pivots):
                v[k] = -rows[i][j]
            kernel.append(v)
    return kernel, pivots


def solve(A, b):
    n = len(A)
    rows, pivots = rref([row + [v] for row, v in zip(A, b)], n)
    if len(pivots) != n:
        raise ArithmeticError('interior complement unexpectedly singular')
    return [row[-1] for row in rows]


def determinant(A):
    """Clear positive denominators and use integer Bareiss elimination."""
    n = len(A)
    if n == 0:
        return ONE
    common = 1
    for row in A:
        for x in row:
            common = bounded(math.lcm(common, x.denominator))
    B = [[bounded(x.numerator * (common // x.denominator)) for x in row] for row in A]
    prev, sign = 1, 1
    for k in range(n - 1):
        pivot = next((i for i in range(k, n) if B[i][k]), None)
        if pivot is None:
            return ZERO
        if pivot != k:
            B[k], B[pivot] = B[pivot], B[k]
            sign = -sign
        value = B[k][k]
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                numerator = bounded(B[i][j] * value - B[i][k] * B[k][j])
                quotient, remainder = divmod(numerator, prev)
                if remainder:
                    raise ArithmeticError('nonexact Bareiss division')
                B[i][j] = bounded(quotient)
            B[i][k] = 0
        prev = value
    denominator = bounded(common ** n)
    return bounded(F(sign * B[-1][-1], denominator))


# Polynomials are ascending exact rational coefficients, with [0] the zero polynomial.
def trim(p):
    i = len(p)
    while i > 1 and not p[i - 1]:
        i -= 1
    return [bounded(x) for x in p[:i]] if i else [ZERO]


def add(p, q):
    result = [ZERO] * max(len(p), len(q))
    for i, x in enumerate(p):
        result[i] = x
    for i, x in enumerate(q):
        result[i] = bounded(result[i] + x)
    return trim(result)


def scale(p, s):
    return trim([bounded(x * s) for x in p])


def multiply(p, q):
    result = [ZERO] * (len(p) + len(q) - 1)
    for i, x in enumerate(p):
        for j, y in enumerate(q):
            result[i + j] = bounded(result[i + j] + x * y)
    return trim(result)


def evaluate(p, t):
    value = ZERO
    for x in reversed(p):
        value = bounded(value * t + x)
    return value


def derivative(p):
    return trim([bounded(i * p[i]) for i in range(1, len(p))])


def divide(p, q):
    if q == [ZERO]:
        raise ArithmeticError('polynomial division by zero')
    r = p[:]
    quotient = [ZERO] * max(1, len(p) - len(q) + 1)
    while r != [ZERO] and len(r) >= len(q):
        degree = len(r) - len(q)
        coeff = bounded(r[-1] / q[-1])
        quotient[degree] = coeff
        for j, x in enumerate(q):
            r[degree + j] = bounded(r[degree + j] - coeff * x)
        r = trim(r)
    return trim(quotient), r


def exact_divide(p, q):
    quotient, remainder = divide(p, q)
    if remainder != [ZERO]:
        raise ArithmeticError('nonexact polynomial division')
    return quotient


def monic(p):
    return scale(p, ONE / p[-1]) if p != [ZERO] else p


def gcd(p, q):
    while q != [ZERO]:
        _, r = divide(p, q)
        p, q = q, r
    return monic(p)


def square_free(p):
    if len(p) == 1:
        return []
    p = monic(p)
    c = gcd(p, derivative(p))
    w = exact_divide(p, c)
    multiplicity = 1
    factors = []
    while w != [ONE]:
        y = gcd(w, c)
        z = exact_divide(w, y)
        if z != [ONE]:
            factors.append((multiplicity, z))
        w = y
        c = exact_divide(c, y)
        multiplicity += 1
    if c != [ONE]:
        raise ArithmeticError('incomplete square-free factorization')
    return factors


def sturm(p):
    sequence = [p, derivative(p)]
    while sequence[-1] != [ZERO]:
        _, r = divide(sequence[-2], sequence[-1])
        if r == [ZERO]:
            break
        sequence.append(scale(r, -ONE / abs(r[-1])))
    return sequence[:-1] if sequence[-1] == [ZERO] else sequence


def variations(sequence, t):
    signs = []
    for p in sequence:
        value = evaluate(p, t)
        if value:
            signs.append(1 if value > 0 else -1)
    return sum(a != b for a, b in zip(signs, signs[1:]))


def interior_witness(D, P, odd, negative_at_zero):
    if negative_at_zero:
        t = F(1, 2)
        for _ in range(MAX_SEARCH_STEPS):
            if evaluate(D, t) < 0:
                return t
            t /= 2
    else:
        sequence = sturm(odd)
        a, b = ZERO, ONE
        count_a = variations(sequence, a)
        # Maintain an interval containing the first odd root and no earlier odd roots.
        # Split near its midpoint at a rational nonroot (degree+1 choices suffice).
        denominator = len(P) + 1
        choices = sorted(range(1, denominator), key=lambda k: (abs(2 * k - denominator), k))
        for _ in range(MAX_SEARCH_STEPS):
            for k in choices:
                t = bounded(a + (b - a) * F(k, denominator))
                if evaluate(P, t):
                    break
            else:
                raise ArithmeticError('too many polynomial roots at split choices')
            if evaluate(D, t) < 0:
                return t
            count_t = variations(sequence, t)
            if count_a > count_t:
                b = t
            else:
                a, count_a = t, count_t
    raise Unresolved('negative polynomial witness search cap')


def sign_certificate(D):
    D = trim(D)
    if D == [ZERO]:
        return {'method': 'identically-zero', 'status': 'PASS'}, None
    P = D[:]
    left, right = 0, 0
    while not P[0]:
        P = P[1:]
        left += 1
    while not evaluate(P, ONE):
        P = exact_divide(P, [ONE, -ONE])
        right += 1
    zero_sign = 1 if P[0] > 0 else -1
    odd, records, odd_roots = [ONE], [], 0
    for multiplicity, factor in square_free(P):
        sequence = sturm(factor)
        at_zero, at_one = variations(sequence, ZERO), variations(sequence, ONE)
        count = at_zero - at_one
        if count < 0:
            raise ArithmeticError('negative Sturm root count')
        if multiplicity % 2:
            odd = multiply(odd, factor)
            odd_roots += count
        records.append({'multiplicity': multiplicity, 'factor': factor,
                        'variations_zero': at_zero, 'variations_one': at_one})
    fail = zero_sign < 0 or odd_roots > 0
    proof = {'method': 'sturm', 'status': 'FAIL' if fail else 'PASS',
             'left_power': left, 'right_power': right, 'P': P, 'sign_at_zero': zero_sign,
             'factors': records, 'odd_root_count': odd_roots}
    if not fail:
        return proof, None
    # An endpoint can be negative; it is a valid polynomial witness. For pair
    # matrices, endpoint PSD guarantees the negative witness lies in the interior.
    for t in (ZERO, ONE):
        if evaluate(D, t) < 0:
            return proof, t
    return proof, interior_witness(D, P, odd, zero_sign < 0)


def interpolate(points):
    """Newton interpolation via incremental exact polynomial corrections."""
    p, basis = [ZERO], [ONE]
    for t, value in points:
        coeff = bounded((value - evaluate(p, t)) / evaluate(basis, t))
        p = add(p, scale(basis, coeff))
        basis = multiply(basis, [-t, ONE])
    return p


def affine(A, B, u):
    return [[bounded((ONE - u) * a + u * b) for a, b in zip(row_a, row_b)]
            for row_a, row_b in zip(A, B)]


def corrected(A, B, d, u):
    L = affine(A, B, u)
    weight = u * (ONE - u)
    return [[bounded(x - weight * d[i] * d[j]) for j, x in enumerate(row)]
            for i, row in enumerate(L)]


def witness_record(a, b, u, f, A, B, d):
    value = form(corrected(A, B, d, u), f)
    if value >= 0:
        raise ArithmeticError('expected strictly negative witness')
    return {'a': a, 'b': b, 'u': u, 'f': f, 'value': value}


def pair_certificate(a, b, moments):
    A, B = moments[a]['A'], moments[b]['A']
    d = [bounded(x - y) for x, y in zip(moments[a]['m'], moments[b]['m'])]
    kernel, complement = kernel_complement(A, B)
    record = {'a': a, 'b': b, 'kernel': kernel, 'complement': complement}
    for f in kernel:
        if dot(d, f):
            record['status'] = 'FAIL'
            record['status_reason'] = 'common-kernel'
            return record, witness_record(a, b, F(1, 2), f, A, B, d)
    r = len(complement)
    if r == 0:
        record['status'] = 'PASS'
        record['status_reason'] = 'zero-quotient'
        return record, None
    U = [[A[i][j] for j in complement] for i in complement]
    V = [[B[i][j] for j in complement] for i in complement]
    g = [d[i] for i in complement]
    points = []
    for k in range(r + 2):
        t = F(k, r + 1)
        points.append((t, determinant(corrected(U, V, g, t))))
    D = interpolate(points)
    proof, t = sign_certificate(D)
    record.update({'D': D, 'sign': proof, 'status': proof['status'], 'status_reason': 'polynomial'})
    if t is None:
        return record, None
    if not ZERO < t < ONE:
        raise ArithmeticError('negative pair endpoint after PSD check')
    v = solve(affine(U, V, t), g)
    f = [ZERO] * len(A)
    for i, x in zip(complement, v):
        f[i] = x
    return record, witness_record(a, b, t, f, A, B, d)


def table_certificate(case):
    data = normalized(case)
    ms = moments(data)
    record = {'normalized': data, 'moments': ms, 'endpoints': [], 'pairs': []}
    for a, m in enumerate(ms):
        A = m['A']
        pivots, terminal, f = psd(A)
        ep = {'a': a, 'pivots': pivots, 'terminal': terminal,
              'status': 'PASS' if f is None else 'FAIL'}
        record['endpoints'].append(ep)
        if f is not None:
            record['status'] = 'FAIL'
            record['witness'] = witness_record(a, a, ZERO, f, A, A, [ZERO] * len(A))
            return record
    for a in range(len(ms)):
        for b in range(a + 1, len(ms)):
            pair, witness = pair_certificate(a, b, ms)
            record['pairs'].append(pair)
            if witness is not None:
                record['status'] = 'FAIL'
                record['witness'] = witness
                return record
    record['status'] = 'PASS'
    return record


def polynomial_certificate(case):
    if set(case) != {'id', 'kind', 'coefficients'}:
        raise Invalid('unexpected polynomial fields')
    D = trim(vector(case['coefficients'], 'coefficients', MAX_POLY_DEGREE + 1))
    proof, t = sign_certificate(D)
    result = {'D': D, 'status': proof['status'], 'sign': proof}
    if t is not None:
        result['witness'] = {'u': t, 'value': evaluate(D, t)}
    return result


def case_certificate(case):
    record = {'id': case['id'], 'kind': case.get('kind')}
    try:
        if case.get('kind') == 'table':
            if 'q' not in case:
                raise Invalid('missing q')
            record.update(table_certificate(case))
        elif case.get('kind') == 'polynomial':
            record.update(polynomial_certificate(case))
        else:
            raise Invalid('unknown case kind')
    except Invalid as exc:
        record.update({'status': 'INVALID', 'reason': str(exc)})
    except Unresolved as exc:
        record.update({'status': 'UNRESOLVED', 'reason': str(exc)})
    return record


def unique_object(pairs):
    result = {}
    for key, value in pairs:
        if key in result:
            raise Invalid('duplicate JSON object key')
        result[key] = value
    return result


def json_rational(x):
    if isinstance(x, F):
        return str(x)
    raise TypeError(type(x).__name__)


def main():
    # Bounded output fractions can require more digits than Python’s default.
    if hasattr(sys, 'set_int_max_str_digits'):
        sys.set_int_max_str_digits(12000)
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('input', type=Path)
    cli.add_argument('output', type=Path)
    args = cli.parse_args()
    if args.output.exists():
        cli.error('output already exists; use a new artifact path')
    if args.input.stat().st_size > MAX_BYTES:
        cli.error('unresolved input byte cap')
    raw = args.input.read_bytes()
    try:
        obj = json.loads(raw, object_pairs_hook=unique_object)
        if not isinstance(obj, dict) or set(obj) != {'schema', 'cases'} or obj['schema'] != INPUT_SCHEMA:
            raise Invalid('invalid input envelope')
        cases = shape(obj['cases'], 'cases', MAX_CASES)
        ids = [case.get('id') if isinstance(case, dict) else None for case in cases]
        if any(not isinstance(i, str) or not i or len(i) > 100 for i in ids) or len(set(ids)) != len(ids):
            raise Invalid('case IDs must be distinct nonempty strings of length at most 100')
    except (Invalid, Unresolved, json.JSONDecodeError, UnicodeDecodeError) as exc:
        cli.error(str(exc))
    records = []
    for case in cases:
        record = case_certificate(case)
        size = len(json.dumps(record, default=json_rational, sort_keys=True, indent=2))
        if size > MAX_CERTIFICATE_CASE_BYTES:
            record = {'id': case['id'], 'kind': case.get('kind'), 'status': 'UNRESOLVED',
                      'reason': 'certificate case byte cap'}
        records.append(record)
    result = {'schema': OUTPUT_SCHEMA, 'input_sha256': hashlib.sha256(raw).hexdigest(),
              'cases': records}
    rendered = json.dumps(result, default=json_rational, sort_keys=True, indent=2, ensure_ascii=True) + '\n'
    with args.output.open('x', encoding='ascii') as out:
        out.write(rendered)


if __name__ == '__main__':
    main()

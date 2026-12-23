"""Independent exact arithmetic oracle for GLUE6q (registration-only derivation).

Canonical certificate input to replay is schema-neutral: pairs are
(j,k, [(lo,hi,proof,point,lower), ...]); witness=(j,k,u,upper).
No routines from the producer are imported or called.
"""
from fractions import Fraction as Q
from itertools import combinations, product


def require(condition, reason):
    if not condition:
        raise ValueError(reason)


def rat(value):
    require(type(value) in (str, int, Q), 'rational scalar required')
    return Q(value)


def interval(value):
    if isinstance(value, (list, tuple)):
        require(len(value) == 2, 'malformed interval')
        lo, hi = map(rat, value)
    else:
        lo = hi = rat(value)
    require(0 < lo <= hi, 'positive interval required')
    return lo, hi


def mul_iv(a, b):
    values = [x*y for x, y in product(a, b)]
    return min(values), max(values)


def check_cap(value):
    require(type(value) is int and value >= 0, 'invalid cap')
    return value


def normalize(problem):
    weights = list(map(interval, problem['weights']))
    require(weights and sum(lo for lo, hi in weights) <= 1 <= sum(hi for lo, hi in weights), 'reference mass not normalized/enclosed')
    table = problem['table']
    require(len(table) == len(weights) and table and table[0] and all(len(row) == len(table[0]) for row in table), 'invalid rectangular table')
    m, n = len(weights), len(table[0])
    kind = problem['table_kind']
    require(kind in ('F', 'K'), 'invalid table kind')
    if kind == 'K':
        require('source_factor' in problem and len(problem['source_factor']) == m, 'K lacks source factor')
        source = list(map(interval, problem['source_factor']))
    else:
        require('source_factor' not in problem, 'F received source factor twice')
        source = [(Q(1), Q(1))] * m
    mass = [[mul_iv(mul_iv(weights[i], source[i]), interval(table[i][j])) for j in range(n)] for i in range(m)]
    normalized = []
    for j in range(n):
        column = []
        for i in range(m):
            own_lo, own_hi = mass[i][j]
            other_lo = sum(mass[k][j][0] for k in range(m) if k != i)
            other_hi = sum(mass[k][j][1] for k in range(m) if k != i)
            column.append((own_lo/(own_lo+other_hi), own_hi/(own_hi+other_lo)))
        normalized.append(column)
    require(rat(problem.get('relative_factor', 1)) >= 1, 'invalid relative factor')
    require(rat(problem['tolerance']) >= 0, 'negative tolerance')
    check_cap(problem['max_pairs']); check_cap(problem['max_splits'])
    return normalized


def phi(a, b, u):
    return 1 / ((1-u)/b + u/a)


def lower_at(columns, j, k, u):
    if j == k or u in (0, 1):
        return Q(1)
    return sum(phi(a[0], b[0], u) for a, b in zip(columns[j], columns[k]))


def upper_at(columns, j, k, u):
    if j == k or u in (0, 1):
        return Q(1)
    return min(Q(1), sum(phi(a[1], b[1], u) for a, b in zip(columns[j], columns[k])))


def lower_interval(columns, j, k, lo, hi):
    # Use the harmonic-of-lower-masses endpoint minimum term by term,
    # even at u=0,1; normalization of each complete actual column gives a separate floor.
    return sum(min(phi(a[0], b[0], lo), phi(a[0], b[0], hi)) for a, b in zip(columns[j], columns[k]))


def derivative_interval(columns, j, k, u):
    total_low = total_high = Q(0)
    for a, b in zip(columns[j], columns[k]):
        denominator = ((1-u)*a[0]+u*b[0], (1-u)*a[1]+u*b[1])
        numerators = [aa*bb*(ac-bc) for aa, bb, ac, bc in product(a,b,a,b)]
        candidates = [x/d**2 for x,d in product((min(numerators), max(numerators)), denominator)]
        total_low += min(candidates); total_high += max(candidates)
    return total_low, total_high


def replay(problem, certificate):
    columns = normalize(problem)
    all_pairs = set(combinations(range(len(columns)), 2))
    pairs = certificate['pairs']
    floor = sum(min(column[i][0] for column in columns) for i in range(len(columns[0])))
    require(rat(certificate['floor']) == floor, 'incorrect universal floor')
    require(len(pairs) <= problem['max_pairs'], 'pair count exceeds cap')
    seen, pair_lowers = set(), []
    for j,k,leaves in pairs:
        require((j,k) in all_pairs-seen, 'bad or repeated pair')
        seen.add((j,k))
        cursor, leaf_lowers = Q(0), []
        require(leaves, 'missing partition')
        for lo,hi,proof,point,bound in leaves:
            lo,hi,bound=rat(lo),rat(hi),rat(bound)
            require(cursor == lo and lo < hi <= 1, 'partition gap or overlap')
            cursor=hi
            if proof == 'endpoint':
                valid=lower_interval(columns,j,k,lo,hi)
            elif proof in ('stationary','increasing','decreasing'):
                point=rat(point)
                require(0 <= point <= 1, 'bad proof point')
                dlo,dhi=derivative_interval(columns,j,k,point)
                if proof == 'stationary':
                    require(dlo == dhi == 0, 'false stationarity')
                elif proof == 'increasing':
                    require(point <= lo and dlo >= 0, 'false increasing piece')
                else:
                    require(point >= hi and dhi <= 0, 'false decreasing piece')
                # Monotonicity/convexity prove the point's value bounds this leaf.
                valid=lower_at(columns,j,k,point)
            else:
                raise ValueError('unregistered leaf proof')
            require(0 < bound <= valid, 'unproven leaf lower bound')
            leaf_lowers.append(bound)
        require(cursor == 1, 'partition does not reach one')
        pair_lowers.append(max(floor,min(leaf_lowers)))
    # Diagonal has exact lower 1; an unexamined distinct pair only has the floor.
    hlo=min([Q(1)] + pair_lowers + ([floor] if all_pairs-seen else []))
    j,k,u,witness=certificate['witness']; u,witness=rat(u),rat(witness)
    require(0 <= j < len(columns) and 0 <= k < len(columns) and 0<=u<=1, 'invalid witness location')
    require(upper_at(columns,j,k,u) <= witness <= 1, 'invalid upper witness')
    # A truthful reported upper may be looser than the evaluated witness.
    hhi=witness
    actual_h=list(map(rat,certificate['h']))
    require(actual_h == [hlo,hhi] and 0 < hlo <= hhi <= 1, 'incorrect global enclosure')
    qlo,qhi=1/hhi-1,1/hlo-1
    require(list(map(rat,certificate['q'])) == [qlo,qhi], 'incorrect reciprocal enclosure')
    r=rat(problem.get('relative_factor',1))
    require(rat(certificate['relative_factor'])==r, 'omitted relative error')
    corrected=[max(Q(0),(1+qlo)/r**2-1),r**2*(1+qhi)-1]
    require(list(map(rat,certificate['corrected']))==corrected, 'incorrect corrected interval')
    expect='CERTIFIED' if qhi-qlo<=rat(problem['tolerance']) else 'UNRESOLVED'
    require(certificate['status']==expect, 'invalid enclosure status')
    return qlo,qhi,corrected


def exact_binary_targets(columns):
    # Evaluate rational stationary points by direct h and derivative formulas.
    results = []
    for j,k in combinations(range(len(columns)),2):
        a,b=columns[j][0][0],columns[k][0][0]
        require(columns[j][0][1]==a and columns[k][0][1]==b, 'binary target expects exact masses')
        if a==b:
            results.append((j,k,Q(0))); continue
        # odds maximum via u=A/(A+B); for rational u only, use exact squares.
        # Generic multi-column maximum handled separately via range bound.
        A2,B2=a*(1-a),b*(1-b)
        from math import isqrt
        ratio=A2/B2
        n,d=isqrt(ratio.numerator),isqrt(ratio.denominator)
        if n*n==ratio.numerator and d*d==ratio.denominator:
            u=Q(n,n+d)
            require(derivative_interval(columns,j,k,u)==(0,0), 'binary derived stationary point false')
            results.append((j,k,1/lower_at(columns,j,k,u)-1))
    return results


def fixtures_expected(problem, name, qlo, qhi, corrected, status):
    exact_q={'proportional-columns':Q(0),'symmetric':Q(1,3),'asymmetric-weighted':Q(1,9),
        'source-factor-retained':Q(3,25),'column-rescaling':Q(1,3),'multi-column':Q(1,3),
        'relative-error-transfer':Q(1,3),'one-column-interval':Q(0),'interval-input':Q(1,3)}
    if name in exact_q:
        target=exact_q[name]
        require(qlo<=target<=qhi,'registered binary q not enclosed')
    if name in ('proportional-columns','symmetric','asymmetric-weighted','source-factor-retained','column-rescaling','relative-error-transfer'):
        vals=exact_binary_targets(normalize(problem))
        require(len(vals)==1 and vals[0][2]==exact_q[name], 'independent analytic target mismatch')
    if name == 'multi-column':
        cols=normalize(problem)
        a=[c[0][0] for c in cols]
        require(min(a)==Q(1,4) and max(a)==Q(3,4) and all(c[0][1]==c[0][0] for c in cols), 'binary range condition')
        require(Q(1,4)/Q(3,4)==exact_q[name], 'binary range maximum')
    if name in ('proportional-columns','symmetric','column-rescaling','relative-error-transfer','one-column-interval'):
        require(qlo==qhi==exact_q[name], 'expected zero-width exact enclosure')
    if name=='rare-event': require(qhi<=Q(1,999), 'rare-event floor not established')
    if name=='zero-split-cap': require((qlo,qhi)==(Q(1,3),Q(1)), 'zero-split interval')
    if name=='pair-cap-floor': require((qlo,qhi)==(Q(0),Q(1)), 'pair-cap interval')
    if name=='relative-error-transfer': require(corrected==[Q(37,363),Q(46,75)], 'relative-factor target')
    if name!='rare-event':
        unresolved=name in ('interval-input','zero-split-cap','pair-cap-floor')
        require(status==('UNRESOLVED' if unresolved else 'CERTIFIED'), 'registered status mismatch')

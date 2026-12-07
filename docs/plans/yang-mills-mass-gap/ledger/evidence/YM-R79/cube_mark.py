"""Two independent exact expansions for the six coupled plaquettes of an open Z2 cube."""
from fractions import Fraction as Q
from itertools import product


def add_path_traces(period, cutoff, weights, degree, electric):
    # Each visit to electric label j contributes (electric*z)^degree[j].
    # The closing edge returns to the first labeled time without a cyclic quotient.
    out = [Q(0) for _ in range(cutoff + 1)]
    def walk(first, last, left, used, weight):
        if left == 0:
            out[used] += weight * weights[last ^ first]
            return
        for j, n in enumerate(degree):
            if used + n <= cutoff:
                walk(first, j, left - 1, used + n, weight * weights[last ^ j] * electric**n)
    for first, n in enumerate(degree):
        if n <= cutoff:
            walk(first, first, period - 1, n, electric**n)
    return out


def main():
    u = t = Q(1, 2)
    # Each cube edge belongs to two adjacent faces. Opposite faces have indices 2k,2k+1.
    edges = [(i,j) for i in range(6) for j in range(i+1,6) if i//2 != j//2]
    # Subsets differing by the complete boundary label the same electric cycle.
    masks = range(32)
    degree = [sum(((s>>i) ^ (s>>j)) & 1 for i,j in edges) for s in masks]
    assignments = [(b, face_weight(b,u)) for b in product((-1,1), repeat=6) if product_sign(b)==1]
    norm = sum(w for _,w in assignments)
    weights = [sum(w*product_sign(b[i] for i in range(5) if (s>>i)&1) for b,w in assignments)/norm for s in masks]
    short = add_path_traces(2,8,weights,degree,t)
    double = add_path_traces(4,8,weights,degree,t)
    defect = [sum(short[i]*short[k-i] for i in range(k+1)) - double[k] for k in range(9)]
    assert short[0] == double[0] == 1 and all(v==0 for v in defect[:8])
    # Independently use the Z2 parity constraint to evaluate one- and two-face expectations.
    mean = (u+u**5)/(1+u**6)
    var = 1-mean**2
    cov = (u**2+u**4)/(1+u**6) - mean**2
    answer = 2*t**8*((var+5*cov)**2 + 5*(var-cov)**2)
    independent_faces = 12*t**8*var**2
    assert cov==Q(144,4225) and answer==Q(28567323,1142440000)
    assert answer==defect[8] and answer-independent_faces==60*t**8*cov**2
    print("first nonzero log-cover coefficient (direct):",defect[8])
    print("coupled covariance coefficient:",answer)
    print("diagonal-only coefficient:",independent_faces)
    print("cross-face correction:",answer-independent_faces)


def product_sign(values):
    result=1
    for v in values:
        result*=v
    return result


def face_weight(b,u):
    result=Q(1)
    for x in b:
        result*=1+u*x
    return result


if __name__=="__main__":
    main()

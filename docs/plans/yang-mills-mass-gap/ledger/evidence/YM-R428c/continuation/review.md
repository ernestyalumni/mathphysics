# K5c6b source review and numerical convention

No energy measurement has been made with these sources.
The two root solvers share only the registered integer
triples and divisors. The query scale is U=10^18.

The primary algorithm drops only dependent columns by exact
Gram minors. Positive row factors are removed to reduce integer
growth. It samples det(x G-H) at consecutive integers by Bareiss
elimination, interpolates exactly in the falling factorial
basis and computes sign variations of the translated polynomial
P(x-y) with zeros ignored. The roots are real by congruence
to a real symmetric matrix on the selected Gram subspace.
Thus Descartes is exact. After removing zero roots the sign
variations of a polynomial and its argument-reflection sum to
at most the degree, and the two lower bounds on these counts
already sum to that degree. The order of vanishing at x
accounts separately for roots on the query grid.

The independent Claude Sonnet program received the integer
matrix format, scales and training rule only. It bisects with
symmetric fraction-free inertia counts, using the sign of the
current pivot times that of its preceding scale. A nonzero
off-diagonal entry on a zero diagonal supplies a pivot by a
simultaneous row and column sum. Exact bisection with the count
strictly below the query returns the lower grid integer. The
number of zeros at that point distinguishes exact grid hits.
The analytic global bounds -12 and 108 follow from 0<=K<=96
and the potential norm at most twelve. Both implementations
include grid-aligned and repeated-root fixtures.

The main score function reuses K5c4b's first thermal path with
the new row count. The independent path uses the unchanged
second thermal reader in the sibling heat directory, then its
selector adapted only for the new family names and row counts.
The energy endpoint and rank fields are compared before scoring.

The registered scalar mutation removes the Hamiltonian cross
term only while retaining the off-diagonal Gram. Log whether
its grid endpoints differ as prescribed. Also test exact
inequality of the quadratic constant terms separately. At a
near-eigenvector pair even a nonzero cross may induce a change
smaller than a grid unit. The supplementary test does not
convert such a grid miss into a pass.

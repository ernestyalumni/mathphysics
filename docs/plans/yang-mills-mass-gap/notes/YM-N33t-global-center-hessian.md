# YM-N33t. Exact global signed Hessian at the uniform center field

## Result

The center configurations in N33 are exact blockwise
global minima on the open unit four-cube, but their
whole-field physical Hessian is indefinite. In quaternion
Lie algebra normalization for the plaquette cost
without \(\beta\), the spectrum per color after removing
linearized vertex-gauge directions is exactly
\[
 \begin{array}{c|rrrrrr}
 \text{eigenvalue}&-4&-2&0&4&6&8\\
 \text{multiplicity}&1&2&1&5&6&2 .
 \end{array}                                                   \tag{1}
\]
In particular the full three-color SU(2) linearized
physical Hessian has nine negative eigenvalues and
three further null eigenvalues. This is a direct
finite algebraic saddle control, independent of the
single-link escape path of N33r. It supplies neither
a nonlinear gauge-quotient spectral statement nor
any heat-bath gap estimate.

## 1. Hessian at a center field

Use an open unit hypercube in dimension \(d\ge2\)
for the calculation. Its vertex, positive-edge and
oriented plaquette cochain spaces are the standard
Euclidean spaces with unit weight per cell. Let
\(z_e=\pm1\) be a central link field whose plaquette
sign is negative in orientation ij and positive in
every other orientation, independent of base.
Write
\[
                     U_e=z_e\exp A_e,\qquad
                              A_e\in\mathfrak{su}(2).
\]
Centrality implies that the first plaquette
logarithm in the relative field is the ordinary
linear curl \((d_1 A)_p\). Since the real quaternion
part of a small exponential is
\(1-|B|^2/2+O(|B|^4)\), the plaquette action
\(E=\sum_p(1-\tfrac12\Re\operatorname{Tr}U_p)\)
has expansion
\[
             E(A)=E(0)+\tfrac12\sum_p z_p |(d_1 A)_p|^2
                                 +O(\|A\|^3).
\]
Thus its Hessian equals \(d_1^*W d_1\) separately
on each color, where \(W\) is the orientation sign
on plaquettes. The linear vertex-gauge subspace is
\({\rm im}\,d_0\), contained in the Hessian kernel
because \(d_1d_0=0\). Use its Euclidean orthogonal
complement for the physical linear quotient.
The simultaneous global conjugation stabilizes
the central field and has zero infinitesimal
orbit direction there; no further linear
vertex-gauge directions are removed. Its
residual nonlinear quotient need not be a
smooth manifold at the central point.

## 2. Tensor product diagonalization

On the open one-dimensional unit interval,
choose the two normalized vertex vectors
\(c=(1,1)/\sqrt2\) and \(o=(-1,1)/\sqrt2\),
and the normalized positive-edge vector \(e\).
The derivative kills \(c\) and maps \(o\)
to \(\sqrt2\,e\). These are orthonormal
bases. On the Cartesian product, every
positive 1-form direction \(a\) has
basis vectors indexed by sets \(S\)
containing \(a\): use \(e\) in axis \(a\),
\(o\) in the other axes of \(S\), and \(c\)
in all remaining axes. Write their
coefficients as \(v_{S,a}\). The analogous
2-form basis in orientation \(a<b\) has
\(e\) in axes \(a,b\) and the same
constant/odd choices elsewhere. Hence
on a fixed active-axis set \(S\),
the curl coefficients in available
orientations are
\[
                 \sqrt2(v_{S,b}-v_{S,a}),\qquad a,b\in S .
\]
No coefficients at different \(S\) mix.
The gradient from the vertex tensor with
odd axes \(S\) has vector proportional
to the all-ones vector on this block.
Thus its orthogonal physical subspace
is the sum-zero vectors indexed by \(S\),
of dimension \(|S|-1\).

Let \(m=|S|\). The precise Hessian block
on all \(m\) coefficients is twice
the signed graph Laplacian
\[
 \begin{cases}
       mI-\mathbf1\mathbf1^T,&\{i,j\}\not\subseteq S,\\
       mI-\mathbf1\mathbf1^T-2(e_i-e_j)(e_i-e_j)^T,
                                   &\{i,j\}\subseteq S .
 \end{cases}                                                   \tag{2}
\]
Here \(e_i,e_j\) are coordinate unit
vectors in the coefficient block.
This follows directly by summing
\(2\epsilon_{ab}|v_b-v_a|^2\) over the
pairs, with only the ij coefficient
negative. On the sum-zero subspace,
when the pair is absent every
eigenvalue is \(2m\). When the pair
is present its antisymmetric direction
has eigenvalue \(2(m-4)\), and the
other \(m-2\) physical directions
have eigenvalue \(2m\).

For \(d=4\), active pairs produce one
negative eigenvalue -4 and five
positive eigenvalues 4. Active triples
containing the marked pair produce
two negative eigenvalues -2 in total,
and the four triple blocks together
produce six positive eigenvalues 6.
The one four-axis block has one
additional zero and two positive
eigenvalues 8. This gives (1), including
all \(17\) physical dimensions per
color (32 edges minus 15 gauge
directions). At the vacuum all signs
are positive, and the corresponding
spectrum is \(4\) with multiplicity
6, \(6\) with multiplicity 8, and
\(8\) with multiplicity 3.

## 3. Scope and higher-dimensional check

The same block calculation gives \(d-1\)
negative directions and
\(\binom{d-2}{2}\) further zero
directions per color in dimension
\(d\ge2\): the negative antisymmetric
directions occur for \(m=2,3\), and
the zero ones for \(m=4\).
The other physical directions are
positive. The total linearized
physical dimension is
\(\sum_{m=1}^d\binom d m(m-1)
=(d-2)2^{d-1}+1\) per color.

This is consistent with the local
one-vertex comparison in N33. In
dimension \(d\) the signed complete-graph
chord form satisfies
\[
 \sum_{a<b}|q_a-q_b|^2-2|q_i-q_j|^2
       \ \ge\ (d/2-2)|q_i-q_j|^2
       \qquad(d\ge4)
\]
since the unsigned sum is
\(d\sum_a|q_a-\bar q|^2\), and
\(|q_i-q_j|^2\le2\sum_a|q_a-\bar q|^2\).
With inactive quaternions set to
identity, this is the outgoing-star
cost change at the uniform-face
field in the open unit \(d\)-cube.
At \(d=4\) N33 gives its exact
quartic equality analysis; at
larger \(d\) the unconstrained
star is quadratically positive
relative to common rotation.
Despite this blockwise positivity,
the whole lattice always has
negative Hessian directions from
the two-axis tensor block.

All calculations use fixed finite
geometry and ordinary Wilson
plaquette action. No numerical
verification or claim about the
continuum limit is made.

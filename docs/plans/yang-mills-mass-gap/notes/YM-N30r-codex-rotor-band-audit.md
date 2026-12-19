# YM-N30r — Independent analytic audit of the two-cube rotor first band

**Verdict:** REVIEW accept the paper calculation at
072c61500d70a83e87b423e322c1352d34657874, including its
explicit full-spin small-coupling bound on this finite open graph.
No numerical or finite-label approximation was used. Independent
model-family review remains required before program reliance.

## 1. Electric band and intermediate projections

In the normalized electric operator \(K=\tfrac12\sum_e n_e(n_e+2)\)
the fundamental label costs \(3/2\). A gauge-invariant fundamental
support is even at every vertex. Since the open rectangular
graph is simple and bipartite, its smallest nonempty cycles are
four-edge elementary squares; all larger even subgraphs have
at least six edges. The character on one square has Haar norm
one. Distinct square states are orthogonal by their distinct
link-center parities. At a cycle vertex of degree two in the
support the invariant fundamental space is one-dimensional.
If any edge has twice-spin \(n\ge2\), the invariant condition
at each endpoint requires the sum of the other incident labels
at least n. These two sets of other edges are disjoint.
The total energy is thus at least \(4+3+3=10\).
This proves the asserted vacuum, first-band dimension eleven
at energy six, and next energy at least nine on the entire
gauge-invariant Hilbert space. Bounded multiplication by M
preserves compact resolvent and the min-max comparisons apply.

For a product of the character with itself, the exact
decomposition is \(1+\chi_{n=2}\) on that plaquette.
The normalized components have energies zero and sixteen
and Haar norm one each. If two plaquettes share no edge, their
character products have fundamental label on eight distinct
edges. The norm follows from independence of their actual
link variables, even at a shared vertex. This product is an
exact K-eigenvector with energy twelve, although its vertex
intertwiner expansion need not be one basis vector.

For a shared edge U, write the two loops (after a possible
orientation reversal) as \(\chi(AU)\) and \(\chi(U^{-1}B)\).
The remaining two three-edge paths are disjoint links;
conditional on U they are independent Haar products.
Consequently the squared norm of the product is one. Projection
onto spin zero on the shared edge is the Haar integral over U.
Fundamental matrix element orthogonality gives explicitly
\[
 \int \sum_{ij}A_{ij}U_{ji}\sum_{kl}(U^{-1})_{kl} B_{lk}\,dU
     =\tfrac12\sum_{ij}A_{ij}B_{ji}=\tfrac12\chi(AB).
\]
The fused path uses six distinct edges and has normalized
character norm one. The projected squared norm is therefore
\(1/4\), leaving \(3/4\) in the shared-edge twice-spin two
channel, by the fundamental tensor product decomposition.
The corresponding energies are nine and thirteen.
Multiplication by the magnetic half-trace supplies the
additional common squared factor \(1/4\). This uses the
full character product in the physical Hilbert space and
its exact shared-edge projection, so it does not exclude
a multiplicity at a degree-four vertex.

## 2. Off-diagonal parity and the orbit matrix

For a face f let \(\partial f\) denote its edge indicator
over \(\mathbb F_2\). The complete two-cube cell complex is
a rectangular solid, hence contractible. Its mod-two
2-cycle space is the image of the boundaries of its two
3-cells. The three nonzero elements are the two cube
surfaces (six faces each) and their symmetric difference
(ten faces, with the shared face canceled). In particular
there is no nonempty relation between at most four face
boundaries.

For f distinct from g, an intermediate term
\(\chi_f\chi_h\) in \(M\phi_f\) and \(\chi_g\chi_k\) in
\(M\phi_g\) can overlap under a spectral projection of K
only if \(\partial f+\partial h=\partial g+\partial k\).
The relation just proved forces either \(h=f,k=g\)
(two squares of characters) or \(h=g,k=f\) (the same
unordered distinct pair). In the former case the nonzero
spin-one plaquette components have different edge supports,
so only the vacuum overlaps. In the latter the complete
products coincide as functions and all projected overlaps
are their squared norms. Thus there are no omitted signed
off-diagonal contributions. In particular \(PMP=0\) since
a product of any three faces has nonzero edge parity.

Computing the denominators independently gives
\[
 \tfrac1{4}\bigl(\tfrac1{6}-\tfrac1{10}\bigr)=\tfrac1{60},
 \quad -\tfrac1{4\cdot6}=-\tfrac1{24},
 \quad -\tfrac1{16\cdot3}-\tfrac3{16\cdot7}=-\tfrac1{21}.
\]
The difference in the latter two is \(-1/168\).
The common vacuum off-diagonal term is \(1/24\) and the
vacuum's own second coefficient is \(-11/24\).
This yields precisely
\(G_2=(7/120)I-(D+A)/168\).

I reconstructed the adjacency counts. An end yz face
meets its four side faces. The middle yz face meets eight.
A side face meets two side faces along the longitudinal
edges, one end face, the middle face, and the opposite-slab
side face on the middle transverse edge. Its degree is
five. The positive Perron vector has three orbit values,
and the quotient \(D+A\) on them is
\[
 Q_{\rm orbit}=\begin{pmatrix}4&0&4\\0&8&8\\1&1&8\end{pmatrix}.
\]
Its determinant polynomial is
\((\lambda-4)((\lambda-8)^2-8)-4(\lambda-8)\).
At \(111/10\) its value is \(-969/1000\), and at \(56/5\)
it is \(416/125\). The derivative is positive for
\(\lambda\ge11\), since there it is at least
\(1+42-4>0\). At the root between these endpoints the
first two orbit coordinates relative to c are positive,
so its lift is a strictly positive eigenvector on the
connected graph. It is the Perron eigenvalue. Thus the
second coefficient is strictly less than \(-1/140\).
For a single cube the constant Perron vector has
eigenvalue eight, giving \(3/280\) as a separate check.

## 3. Global odd parity, exact resolvent errors and inertia

One can construct the magnetic flip explicitly on this
open graph. Multiply each positively oriented edge
\((x,\mu)\) by the central sign
\[
 \epsilon_{x,\mu}=(-1)^{\sum_{\nu<\mu}x_\nu}.
\]
The product of the four signs on any elementary coordinate
plaquette is minus one, by cancellation of all offset
numbers except the cross increment in its later direction.
This unitary change commutes with K and the site gauge
action. It sends M to \(-M\), acts as minus identity on P
and plus identity on the vacuum. Thus a sandwich containing
three M factors and otherwise the projections and unperturbed
resolvents vanishes on either subspace: conjugation changes
the odd product's sign while acting by the same scalar at
its two ends. This holds at every test lambda, not only the
unperturbed energy.

For \(|u|\le1/44\) the perturbation norm is at most \(1/4\).
On the complement Q of the band, for lambda in the
stated interval about six, the distance to the unperturbed
Q-spectrum is at least \(11/4\), and to the perturbed
Q-spectrum at least \(5/2\), using min-max on Q itself.
The inverse norms \(4/11\) and \(2/5\) follow. The
Schur eigenvalue shift is at most
\(121u^2(2/5)<49u^2\) for \(u\ne0\).
The resolvent expansion of the paper with the vanishing
odd term leaves the exact fourth-order error coefficient
bounded by
\[
 121\left[49\frac4{11}\frac13+
             \left(\frac4{11}\right)^2 121\frac25\right]
  =\frac{22396}{15}<1600 .
\]
The same calculation for the vacuum uses unperturbed
complement spectrum at least six, perturbed distance at
least \(11/2\), and the scalar shift at most \(22u^2\).
It gives
\[
 121\left[22\frac4{23}\frac16+
            \left(\frac4{23}\right)^2 121\frac2{11}\right]
  =\frac{250228}{1587}<170 .
\]
The vacuum odd resolvent term vanishes by the same global
sign flip. No truncation of the Q-resolvent enters these
bounds.

For the band selection, let \(w_{\min}\) be the smallest
eigenvalue of the exact W. The test values
\(6+u^2w_{\min}\pm1600u^4\) lie in the smaller resolvent
interval, since \(\|W\|\le121/3\) and
\(121/3+1600/44^2<49\).
At the lower test the Schur complement is positive
semidefinite; at the upper it has a nonpositive direction.
The Q block has exactly one negative direction and no
kernel throughout this interval (its vacuum-related
eigenvalue is below and the rest are above). The Schur
congruence is legitimate for the full unbounded Hamiltonian:
the off-diagonal block is bounded and its Q-inverse maps
into the Q operator domain. The triangular inverse
change on \(P\oplus Q\) is bounded and preserves the
quadratic-form domain. The congruence therefore preserves
the number of negative directions, and of nonpositive
directions when a kernel is present, by its invertible
map of form subspaces. At the lower test there is at
most one negative direction, implying the second
eigenvalue is at least the test. At the upper test
there are at least two nonpositive directions, implying
the second eigenvalue is at most the test. This is the
claimed lowest-excitation bracket by min-max, not merely
an interval around some unspecified band eigenvalue.

Subtracting the separately enclosed vacuum energy gives
the error \(1770u^4\) in the asserted gap expansion.
For \(0<|u|\le10^{-3}\) we have
\(1770/10^6<3/1400=1/140-1/200\). The explicit bound
\(\Delta(u)\le6-u^2/200\) follows with the full rotor's
electric spectrum. Its regime is very small magnetic
coupling on the two-cube open spatial graph. It does
not establish a continuum mass gap or a thermodynamic
limit.

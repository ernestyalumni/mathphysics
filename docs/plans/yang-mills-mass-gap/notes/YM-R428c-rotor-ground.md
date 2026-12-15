# YM-R428c K1. A spatial-volume-independent estimate for the physical SU(2) rotor

## Result

Fix the spatial lattice spacing. Take the continuous-time
Hamiltonian of R98 and R100 on any periodic cubic spatial lattice
of **even side \(L\ge4\)**. Write \(B>0,\ u=bB,\ N=3L^3\) and
\[
 \mathcal H=B H=K-uM,\qquad
 K=-\tfrac12\sum_e\Delta_{S^3,e},\qquad
 M=\tfrac12\sum_P\chi_1(U_P).
\]
Here \(\chi_1\) is the fundamental trace, \(\Delta\) is
nonpositive and the Hilbert space is gauge invariant with
probability Haar measure. Include every spatial link, every
representation and all center sectors. Denote the gap of H
by \(\Delta_L\).

**Proposed theorem.** For
\[
  |u|<u_*=\frac{24-9\sqrt6}{5},\qquad
  B\Delta_L\ \ge\
       6\sqrt{1-\tfrac83|u|+\tfrac5{18}|u|^2}.                  \tag{1}
\]
The positive square root is required. In particular the
dimensionless lower bounds exceed 5.9686 at \(u=1/256\),
3.5531 at \(u=1/4\) and 0.2846 at \(u=0.39\).
A simpler proof without the degree-two refinement gives
\(6\sqrt{1-8|u|/3}\) for \(|u|<3/8\). Both bounds are uniform
in the spatial side in the stated family. The proof constructs
a convergent series for the ground logarithm with a bound per
link. It leaves the lattice spacing fixed. There is no claim
about taking the spatial continuum limit.

## Labels

**Conjectured** under the project's independent review standard
for the analytic argument. **Reproduced** for finite fusion,
orientation, geometry and rational checks. **Inconclusive** for
four-dimensional continuum Yang–Mills.

## Evidence

### 1. The representation norm and the choice of orientation

Color the vertices black and white by parity. Orient **every**
edge from black to white, inverting its link variable when
necessary. These are independent Haar coordinates. K is unchanged
by such an isometry. The scalar magnetic action is the trace
around each plaquette with the appropriate inversions. Even
side length makes the orientation consistent across the seams.

Index the product Peter-Weyl expansion by twice-spins
\(\alpha=(i_e)_e\), and write it with all dimension factors
absorbed into the matrices,
\[
 f(U)=\sum_\alpha\operatorname{Tr}(C_\alpha\pi_\alpha(U)),\qquad
 \pi_\alpha(U)=\bigotimes_e\pi_{i_e}(U_e),\qquad
 \|f\|_{\mathcal A}=\sum_\alpha\|C_\alpha\|_1 .
\]
The matrix norm is the sum of singular values. Put
\(d_i=i+1,\ k_i=i(i+2)/2,\ k_\alpha=\sum_e k_{i_e}\).
The operator K multiplies block \(\alpha\) by \(k_\alpha\).
The norm controls the supremum norm and makes \(\mathcal A\)
a Banach algebra. To see the product bound, represent the
product of two blocks with \(C_\alpha\otimes C_\beta\),
reorder by bonds and decompose each tensor product of two
SU(2) irreducibles unitarily. Each allowed output label occurs
once for fixed inputs. Only diagonal blocks survive the matrix
trace. Their trace norms sum to at most the original trace norm
by pinching, equivalently averaging independent diagonal block
signs. Sum over input pairs by the triangle inequality.

In this orientation the black vertex gauge actions operate
on the left of the representation matrix, and the white ones
on the right. Gauge averaging gives
\(C_\alpha=P_{\rm white} C_\alpha P_{\rm black}\), where each
projection is onto the simultaneous vertex invariants on its
color. Thus each nonzero singular term \(\sigma |v\rangle
\langle w|\) has unit vectors v and w separately invariant
under the white and black vertex groups, respectively. For
either vector the reduced density matrix of a single edge e
is \(I_{d_i}/d_i\). The group at its endpoint acts simultaneously
on its incident factors. Tracing out every factor except e
therefore gives a matrix commuting with the irreducible
representation on e, and the trace is one. Entanglement among
other edges causes no change in this one-edge conclusion.

For a four-edge character
\(\chi_i(U_1 U_2^{-1}U_3 U_4^{-1})\) the coefficient is a
rank-one matrix between the two endpoint pairings. In the
usual weight basis with indices from 0 to i,
\((\pi_i(U)^{-1})_{a b}=(-1)^{a-b}\pi_i(U)_{i-b,i-a}\)
by the invariant alternating form on the fundamental and its
symmetric powers. Expanding the trace, the row indices of
the four matrices are \((p,i-r,r,i-p)\), the columns
\((q,i-q,t,i-t)\), and their sign is \((-1)^{p+r+q+t}\).
Each pairing vector has \(d_i^2\) signed unit entries and
norm \(d_i\). Thus the character has trace norm \(d_i^2\)
and the fundamental **half** trace has norm two. Since the
N plaquettes have distinct representation labels,
\(\|M\|_{\mathcal A}=2N\).

A spatial symmetry of the bipartite graph either preserves
both colors or interchanges them everywhere. In the first case
the links are permuted. In the second they are also all inverted.
For the product representation this is a **whole transpose**
up to unitary changes of bases by self-duality, preserving the
norm on each permuted block. A single-link inversion can change
this norm. No invariance under arbitrary partial transposes
is assumed. In particular a spatially symmetric scalar g has
the same electric budget at every link,
\[
 \sum_\alpha k_{i_e}\|C_\alpha(g)\|_1
       = \frac1N\|K g\|_{\mathcal A}=R(g).                      \tag{2}
\]
This uses transitivity on the unoriented bonds and the fact
that the three-dimensional periodic cube has N bonds.

### 2. A local product estimate at every spin

Use the bilinear expression
\[
 \Gamma(g,f)=(Kg)f+g(Kf)-K(gf)
             =\sum_e\nabla_e g\cdot\nabla_e f,
\]
with no complex conjugation. Fix two physical Fourier blocks
and one common edge, with labels i and j. In the component
with fused edge label l the gradient contribution of that
edge has coefficient \(k_i+k_j-k_l\). The allowed labels
are \(l=|i-j|, |i-j|+2,\ldots,i+j\).

For a pair of normalized singular terms consider the product
vectors at the two ends of their tensor matrix. The reduced
density on this edge is \(I/(d_i d_j)\) for both product
vectors. For a fixed l let \(P_\gamma\) run over the joint
output projections whose label at this edge is l. With V and
W the two product vectors, the trace norms of the diagonal
terms satisfy
\[
 \sum_{\gamma:\gamma_e=l}\|P_\gamma V\|\,\|P_\gamma W\|
 \le\left(\sum_{\gamma:\gamma_e=l}\|P_\gamma V\|^2\right)^{1/2}
     \left(\sum_{\gamma:\gamma_e=l}\|P_\gamma W\|^2\right)^{1/2}
 =\frac{d_l}{d_i d_j}.
\]
Summing **all** other output labels is essential. The
one-edge projections have rank \(d_l\), and the remaining
link identities are complete. This treats one edge at a time,
without asserting independence of the output labels.

The resulting absolute coefficient satisfies
\[
 A_{ij}:=\sum_l\frac{d_l}{d_i d_j}|k_i+k_j-k_l|
                \le \tfrac23 k_i k_j .                         \tag{3}
\]
For the proof use angular momentum generators \(\mathbf J_i\)
of spin \(i/2\), so \(2\mathbf J_i^2=k_i I\).
The signed difference is \(-4\mathbf J_i\cdot\mathbf J_j\)
on the tensor product. Its normalized trace is zero. The
normalized trace of \(J_i^a J_i^b\) is \(k_i\delta_{ab}/6\)
by rotational invariance and the Casimir. Hence its squared
difference has normalized trace \(4k_i k_j/3\). Cauchy-Schwarz
implies (3) when \(k_i k_j\ge3\). A zero label contributes
zero. The only other case is \(i=j=1\), with differences
3 and \(-1\) of weights \(1/4\) and \(3/4\). Their mean
absolute value is \(3/2=(2/3)k_1^2\).

Multiply by the singular values and sum. For spatially
symmetric physical g and **any** physical f this proves
\[
 \begin{aligned}
 \|\Gamma(g,f)\|_{\mathcal A}
 &\le \tfrac23\sum_e
    \left(\sum_\alpha k_{\alpha_e}\|C_\alpha(g)\|_1\right)
    \left(\sum_\beta k_{\beta_e}\|C_\beta(f)\|_1\right)\\
 &= \tfrac23 R(g)\|K f\|_{\mathcal A}.                           \tag{4}
 \end{aligned}
\]
No independent norm on the whole volume occurs in the first
factor. Finite sums prove (4) initially. Absolute convergence
and truncating the symmetric input on complete symmetry
orbits give it whenever both K norms are finite.

### 3. Solving for the ground logarithm

Let \(\Pi\) remove the Haar constant. On spatially symmetric
gauge-invariant functions with zero constant, use the Banach
norm R of (2). Completeness follows by applying K blockwise
and using its bounded inverse on the nonconstant labels.
The logarithmic eigenfunction equation in this space is
\[
       g=K^{-1}\Pi\{uM+\tfrac12\Gamma(g,g)\}.                    \tag{5}
\]
The right side preserves all required symmetries. Its norm
on a ball of radius r is at most \(2|u|+r^2/3\) by (4).
Its Lipschitz constant there is at most \(2r/3\), by bilinearity.
For \(|u|<3/8\) take
\[
              r=\tfrac32(1-\sqrt{1-8|u|/3}).
\]
This gives a contraction, including for complex u in a closed
disk strictly inside the stated radius. For real u the fixed
point is real, since iteration from zero preserves real functions.

Here is the separate refinement of (5). Define formal coefficients
\(g_n\) by
\[
 K g_1=M,\qquad
 K g_n=\tfrac12\Pi\sum_{j=1}^{n-1}\Gamma(g_j,g_{n-j}).
\]
At every order these are finite Fourier polynomials. Since
\(K\chi_P=6\chi_P\) for the fundamental character of a square,
\(g_1=\sum_P\chi_P/12\). For identical squares
\[
 \Gamma(\chi_P,\chi_P)=12-4\chi_{2,P},
\]
because \(\chi_P^2=1+\chi_{2,P}\) and the adjoint square
costs 16. Removing the constant, these terms contribute at
most \(4\cdot9/(2\cdot12^2)=1/8\) per link to \(R(g_2)\).
Two distinct squares contribute only when sharing an edge.
For \(L\ge4\) each square shares exactly one edge with each
of its twelve neighbors. The \(6N\) unordered pairs contribute
at most \(6(3/2)4^2/12^2=1\) per link by (3) and the norm of
the fundamental character. The two orders cancel the factor
\(1/2\) here. Therefore
\[
                    R(g_1)=2,\qquad R(g_2)\le9/8 .
\]
For \(n\ge3\), (4) bounds \(R(g_n)\) by a scalar recursion
with coefficients \(r_1=2,\ r_2=9/8\) and
\(r_n=\sum_{j=1}^{n-1}r_j r_{n-j}/3\). Its generating function
at nonnegative w satisfies
\[
 r(w)=2w-\tfrac5{24}w^2+\tfrac13 r(w)^2
     =\tfrac32\left(1-\sqrt{1-\tfrac83w+\tfrac5{18}w^2}\right). \tag{6}
\]
The negative correction in the polynomial identity accounts
only for the sharper positive second coefficient. All series
coefficients are nonnegative. The two simple discriminant
roots are positive, the smaller equal to \(u_*\). The analytic
branch at zero converges on \(|w|<u_*\). Thus
\(\sum_{n\ge1}u^n g_n\) converges absolutely in R for
\(|u|<u_*\), satisfies (5) by absolute multiplication, and
has \(R(g)\le r(|u|)<3/2\). This argument for the extended
range does not use invariance of a ball under the coarser
contraction estimate. For any \(|u|<v<u_*\) it also gives the
volume-independent remainder
\[
 R\left(g-\sum_{n=1}^{m}u^n g_n\right)
       \le r(v)(|u|/v)^{m+1}.                                    \tag{7}
\]

### 4. From the logarithm to every physical excitation

At fixed L the condition \(\|K g\|_{\mathcal A}<\infty\)
implies a \(C^2\) representative. A first invariant derivative
on a spin i representation inserts a generator of norm at
most a constant times i. Two derivatives on one bond or
on two bonds cost at most a fixed multiple of the total
\(k_\alpha\). The Fourier sums for these derivatives converge
uniformly. Consequently (5) yields pointwise
\[
 \frac{(K-uM)e^g}{e^g}=K g-\tfrac12\Gamma(g,g)-uM
                 =-\int(\tfrac12\Gamma(g,g)+uM)\,dU=E(u),
\]
a scalar by projection. For real u put \(\psi=e^g>0\).
On a compact connected product manifold integration by parts
gives the exact ground-transform form
\[
 \langle\psi f,(\mathcal H-E)\psi f\rangle
     =\tfrac12\int \psi^2\sum_e|\nabla_e f|^2\,dU .
\]
Thus E is the simple ground energy, including on the physical
subspace. For example the degree-two term of \(E/N\) is
\(-1/24\) from the constant in the preceding repeated square,
in agreement with R100.

At fixed finite L the smooth bounded potential and ellipticity
give compact resolvent and smooth eigenfunctions. For an
elementary justification use the product Laplacian Sobolev
scale. If an eigenfunction is in \(H^m\), its equation has
right side a smooth multiplier times that function and the
Fourier inverse of \(1+K\) gains two derivatives. Iteration
and Sobolev embedding give smoothness. This also applies to
\(\psi\) and hence its reciprocal. Smooth functions have
finite \(\|K f\|_{\mathcal A}\) here. Indeed with
\(d_\alpha=\prod_e d_{\alpha_e}\), orthogonality gives
\(\|C_\alpha\|_1\le d_\alpha\|f_\alpha\|_2\).
Cauchy-Schwarz with sufficiently many powers of \(1+K\)
suffices since \(\sum_\alpha d_\alpha^2(1+k_\alpha)^{-m}\)
converges for large m at fixed L. The number of derivatives
used in this membership argument can depend on L. No Sobolev
constant enters (1).

For a physical eigenfunction at energy \(E+\lambda\) with
\(\lambda>0\), divide it by \(\psi\) and remove its Haar
mean, obtaining a nonzero physical f. The equation modulo
constants becomes
\[
                    (K-\lambda) f=\Pi\Gamma(g,f).               \tag{8}
\]
The removed mean need not vanish in the vacuum's weighted
inner product. Its removal is legal because the derivative
and K kill constants and \(\Pi\) removes the remaining scalar.

Every nonconstant physical Fourier block costs at least six.
An active subgraph cannot have a degree-one vertex by Gauss
invariance. It contains a cycle, of length at least four
on this graph. Each active edge costs at least \(3/2\).
The elementary square attains six. At \(L=4\) straight
winding loops also attain it and are included. For
\(0<\lambda<6\) the left side of (8) in the block sum norm
is at least
\((1-\lambda/6)\|Kf\|_{\mathcal A}\).
The right side is at most \((2/3)r(|u|)\|Kf\|_{\mathcal A}\)
by (4). Division gives (1) using (6). For \(\lambda\ge6\)
the same lower bound is automatic. The simplicity of the
vacuum and the entire physical spectral gap follow at each
allowed spatial size. A non-self-adjoint drift norm in
\(\mathcal A\) is sufficient because every actual physical
eigenfunction yields (8).

### 5. What the control approximates

Equation (7) controls the logarithm's derivatives per link.
For example, define \(g^{(m)}=\sum_{n=1}^m u^n g_n\). Then
the discarded drift on **any** physical test function satisfies
\[
 \|\Gamma(g-g^{(m)},f)\|_{\mathcal A}
 \le \tfrac23 r(v)(|u|/v)^{m+1}\|K f\|_{\mathcal A}.
\]
This is a local approximation guarantee for a tensor expansion
of the logarithm. A monomial of order n is built from n
plaquette insertions. At every merge a common active bond
is required by the derivative. Its original face set therefore
lies in a connected union of at most n plaquettes joined by
edges. Projection to nonconstant blocks may shrink its final
support. A link label never exceeds n under successive
fundamental fusions. The inverse of K divides each nonconstant
block by a number determined by its active labels and introduces
no new links. Thus a finite coefficient can be assembled from
local spin tensors with no spin or distance truncation beyond
the order itself.

A normalized many-body wavefunction involves exponentiating
the sum over the whole lattice. The logarithm estimate does
not give a size-independent overlap with that wavefunction.
In particular (7) cannot simply replace the Ritz-vector
hypothesis in C6.

### 6. Position relative to earlier work

The exponential ground-state representation and the equation
for a multiplier times that ground state are established
coupled-cluster methods. See Schütte, Zheng and Hamer,
[The Coupled Cluster Method in Hamiltonian Lattice Field
Theory](https://arxiv.org/pdf/hep-lat/9603026), section 3,
equations (21)–(24). For a numerical SU(2) application in two
spatial dimensions see Wichmann et al.,
[SU(2) Glueballs](https://arxiv.org/pdf/hep-lat/0112015).
General perturbation theory for weakly interacting lattice
Hamiltonians has a much broader history, including Yarotsky's
[quasiparticle analysis](https://arxiv.org/abs/math-ph/0411042).
The present constants are derived here. No priority claim or
appeal to a general perturbation theorem is needed.

R98c gives a dimensionless gap of at least \(\log(2)/4\)
for \(0\le u\le1/256\) at fixed finite spatial mesh and
a separate thermodynamic statement in its own range.
R103 gives a lower bound tending to six as \(u\downarrow0\),
using the physical four-link cost in a cluster expansion,
with finite spatial sides at least four. Here the orientation
assumption restricts (1) to even cubes. For those Hamiltonians
the simpler lower at \(1/256\) is already \(>5.9686\), and
the radius in (6) extends beyond 0.39. Neither earlier proof
is needed for (1). In particular a stronger finite-volume
estimate does not extend the uniqueness conclusions of R98c
without additional work.

### 7. Exact finite controls and replay

The design is at `46ac09ee`, the two implementations at
`97264d1c`. The first uses the fusion rule, determinants
of the monomial-basis tridiagonal matrices for twice the signed
Casimir difference, explicit inverse matrices on a square,
directed lattice incidences and the positive coefficient
recursion. The independent programs supplied by Claude Sonnet
use weight multiplicity differences, characteristic factors,
outer products of endpoint singlets, undirected edges and
the binomial series. The grid reader's heading was removed
before freezing. Both sides agree exactly on all 51,734 records.

| Check | Records |
|---|---:|
| Fusion moments, \(0\le i,j\le96\) | 9,409 |
| Characteristic polynomials at every weight, \(i,j\le12\) | 2,197 |
| Nonzero square entries through label ten | 39,974 |
| Two majorants through order 64 | 128 |
| Directed lower comparisons | 22 |
| Periodic geometry at \(L=4,6,8,12\) | 4 |

For each block, determinant values at distinct integers through
its dimension determine the polynomial. The maximum ratio to
the right side of (3) outside \((1,1)\) among the tested
nonzero spins is \(2/3\), at \((1,2),(2,1)\). The unscaled
fundamental character has rank one and norm four under a
whole transpose, but rank four and norm eight under a
single-link partial transpose. The checks rejected an omitted
highest spin, a lost multiplicity, a wrong inverse, an edge
count error, a reversed refinement sign and an unsafe radius.
These finite tests do not prove (3) at all spins or establish
the spectral comparison.

From `ledger/evidence/YM-R428c/ground` with an existing
absolute OUT directory, use Python 3.10 or later.

```sh
python3 -I -B local.py create "$OUT" > "$OUT/producer.txt"
python3 -I -B independent.py > "$OUT/independent.txt"
python3 -I -B geometry.py >> "$OUT/independent.txt"
python3 -I -B local.py verify "$OUT" > "$OUT/verify.log"
HASHFILE="$PWD/results.sha256"
(cd "$OUT" && sha256sum -c "$HASHFILE")
```

## Not done / not checked

This result concerns the strongly electric regime of a
continuous-time **spatial lattice** theory. It neither controls
the required weak bare coupling nor removes a spatial cutoff.
The expression in (1) is a lower bound. A uniform bound on the
remainder of the actual R100 excitation expansion is a separate
question. A Sol paper review examined the orientation and
pinching estimate and the unrefined fixed point. Cross-family
proof review and formal verification of the full argument
remain open.

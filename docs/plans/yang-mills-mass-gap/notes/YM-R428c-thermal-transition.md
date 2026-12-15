# YM-R428c K5. A thermal crossover and a rank law at small spatial interaction

## Result

Consider either the continuous-time SU(2) rotor of K1 or
the physical Wilson step of K3b. Keep the spatial lattice
spacing fixed. Take **even \(L\to\infty\)** on the periodic
cubic lattice with \(V=L^3,\ N=3V\). Use dimensionless
excitation energies \(\Delta_i\) and vacuum-normalized
moments \(Z_p=1+\sum_{i\ge1}e^{-p\Delta_i}\) from K4b.
The sector sum is over the whole physical space.

| Setting | Free fundamental edge cost \(\kappa\) | Perturbation \(\xi\) |
|---|---:|---:|
| Hamiltonian \(BH=K-uM\) | \(3/2\) | \(4u/3\) |
| Wilson, temporal t and spatial s | \(-\log(I_2(t)/I_1(t))\) | \(8s/(1-e^{-4\kappa})\) |

In the second setting t may vary with L and is strictly
positive. Both spectral sums allow real \(p>0\) by
positive functional calculus. The Wilson path integral
uses integer p. Define \(q=p\kappa\).

**Proposed theorem conditional on K1, K3a, K3b, K4a and
K4b in the respective settings.** If
\[
       |\xi|^2\log N\longrightarrow0,\qquad
       N e^{-4q}\longrightarrow\lambda\in(0,\infty),            \tag{1}
\]
then
\[
 \boxed{\displaystyle
     \log Z_p\to\lambda,\qquad Z_{2p}\to1,\qquad
     H_p=\log(Z_p^2/Z_{2p})\to 2\lambda.}                        \tag{2}
\]
The comparison is of entire physical traces, with no
representation cutoff. The perturbation can be nonzero
at every finite size. Its required smallness is part of
the statement.

For each fixed \(j\ge1\), a band near normalized energy
\(\Delta/\kappa=4j\) has multiplicity
\(N^j/j!+O_j(N^{j-1})\) and tends to thermal probability
\(e^{-\lambda}\lambda^j/j!\). The other energies carry
vanishing total probability after taking first a large
volume and then a large band cutoff. The vacuum is the
term \(j=0\). The dominant bands can all be taken in the
neutral sector up to a negligible contribution.
The word “band” here refers to a group separated at
its boundaries, with the precise choice below. It
does not imply equal eigenvalues throughout.

For a projection of total rank R let the **best retained
fraction** be the sum of the R largest normalized thermal
weights, including the vacuum. For fixed \(j\ge1\) and
\(R/(N^j/j!)\to a\in(0,\infty)\) this fraction tends to
\[
 e^{-\lambda}\left(\sum_{l=0}^{j-1}\frac{\lambda^l}{l!}
               +\min(a,1)\frac{\lambda^j}{j!}\right).          \tag{3}
\]
Every fixed positive total rank retains only
\(e^{-\lambda}+o(1)\). These are best-subspace statements.
A local tensor bond dimension is not the total rank on
a spatial slice.

For the specific Wilson aspect \(L=2p\), take
\[
 t=\frac{2p}{\log p+b},\qquad (st)^2\log p\to0,
                 \qquad b\ \text{fixed and real}.              \tag{4}
\]
Then \(\lambda=24e^{-3b}\). In particular \(H_p\)
tends to \(48e^{-3b}\). The limiting cost is a
smooth function of b. We use crossover to describe this
change as coupling and volume increase together. It
does not hold here along an isotropic weak-coupling
trajectory. The physical lengths of this anisotropic
box need not have fixed ratios.

## Labels

**Conjectured** for the analytical argument, subject
to source review of the proof and its dependencies.
**Inconclusive** for removal of the spatial cutoff.

## Evidence

### 1. A local refinement of the drift bound

Use the Fourier notation of K4b at `4fc45061`, the orientation
of K1, and \(k_\alpha=\sum_e k_{\alpha_e}\) for the free
cost. Here \(k_i=i(i+2)/2\) in K1 and \(k_i=L_i(t)\)
in K3b. In both cases \(k_i\ge i\kappa\).
The drift term in the evolution of a centered ratio y is
\(\mathcal B(\tau)Ky\) where K is diagonal with these
costs. For a single input label \(\alpha\), expand that
term in \(\xi\). At each order \(n\ge1\) write the
coefficient as a sum over the input bonds e of maps
\(A_{n,e}\) acting on \(y_\alpha\). These are the
individual common-link product defects of K1 or K3a.
They have the following properties.

* Uniformly in phase and size, for nonnegative numbers
  \(d_n\) independent of t,
  \[
    \sum_\beta\|(A_{n,e}y_\alpha)_\beta\|_1
          \le d_n k_{\alpha_e}\|y_\alpha\|_1,\qquad
          D(v)=\sum_{n\ge1}d_n v^n<1/3                         \tag{5}
  \]
  at some fixed \(v>0\).
* If an output label \(\beta\) is present, its edge
  labels can be obtained by fusing n elementary
  fundamental plaquettes into \(\alpha\), among which
  at least one uses e. The chosen face on e can be used
  first. For this support statement, intermediate
  assignments of labels need not be physical.

For (5) in K1, the one-edge estimate before the sum
in K1 (4) has the electric budget of the nth ground-log
coefficient on that edge as its first factor. Symmetry
makes this budget identical on each edge. Apply K1
(6) with \(|u|=3v/4\) to obtain
\(D(v)=1-\sqrt{1-2v+5v^2/32}\). In K3b use (7) and (9)
there **before** summing over e, with its projective
norm for the time dependence. Use the coarse
\(\theta=2\) in F and no quadratic improvement. The
majorant \(R(v)=v+F(R(v))\) is analytic near zero by
\(F(0)=F'(0)=0\), with nonnegative Taylor coefficients.
Substituting the ground-log coefficients in the
individual \(D_{m,e}\) terms gives
\(D(v)=F'(R(v))\). This tends to zero with v, so a
single small fixed v suffices. In both settings the
charge \(k_{\alpha_e}\) in (5) comes from the one
ratio input. This step would not follow from a bound
only on the total summed drift.

For the support assertion, each first-order ground-log
term is a sum of fundamental squares. Multiplication of
Fourier blocks on one edge obeys the SU(2) tensor
product rule. Every nonlinear merge in the logarithm
uses products and diagonal multipliers. In particular
the jump differences expanded in K3a are linear
combinations of products of factors and products
acted on by diagonal multipliers. The inverse electric
operator, the scalar time integrals and the constant
projection do not create new representation labels.
Induction therefore gives n ancestral faces with
repetitions allowed for each order-n drift term.
An active common edge e must occur on at least one
ancestral face. The presence of a given final edge
label implies its occurrence in the tensor product
of the input with all those fundamental factors on
that edge. By associativity it can be reached by
successive tensoring in **any** prescribed order,
if one is free to choose intermediate labels on
each edge. This argument on representation labels
requires no compatible ordering of intermediate
intertwiners at different vertices.

### 2. Weighting well separated squares

The graph argument here uses even \(L\ge4\). For an arbitrary assignment of nonnegative
edge labels, connect active bonds by common vertices.
Call a component pure if it consists of an elementary
square with all four labels one. Say that two distinct
square types conflict if a single elementary face has
a vertex on each. A pure component is good if it
conflicts with no other pure component. Define \(G(\alpha)\)
as the **maximum cardinality** of a nonconflicting subset
of the pure components. Every good component occurs in
every such maximum.

Fusing a single fundamental face increases G by at most
one. Every newly pure component has a vertex on the
face that changed. Otherwise neither its labels nor
the active edges attaching to it have changed. Thus
all newly pure components conflict with one another.
All surviving pure components already existed, and
their mutual conflict relation is unchanged.

If the face uses an edge of a good component, G instead
decreases by at least one. When the face is that square,
all its four labels change to zero or two. The old
square was isolated in the active graph, so no pure
component is created at its vertices. For a distinct
face sharing a bond, the other three old edges survive.
The two new side bonds at the ends of the common edge
were absent by purity and must now carry label one.
All four vertices of the new face belong to one
connected component containing at least these five
edges, whatever happens to the common and opposite
bonds. No new pure component can touch this face.
The former good component, mandatory in every maximum,
is lost. The argument applies also when intermediate
labels are unrestricted.

Apply the following weights only once \(0<|\xi|\le v\),
which eventually covers every nonzero term of (1).
Use \(\rho=|\xi|/v\in(0,1]\) and
\(w_\alpha=\rho^{-G(\alpha)}\). The weights are bounded
between one and \(\rho^{-V/4}\) at each finite size.
A transfer from \(\alpha\) to \(\beta\) in \(A_{n,e}\)
has \(G(\beta)-G(\alpha)\le n-2\) if e belongs to
a good component. Indeed use an ancestral face on e
first, then the n-1 other faces. On the remaining
edges the change is at most n. Thus the weight ratio
is at most \(\rho^{2-n}\) on good input edges, and
at most \(\rho^{-n}\) on the others. These bounds depend
only on the input label, edge and order. They remain
valid if contributions from different ancestors were
combined in the unweighted estimate for that order
and edge.

Let \(k_g(\alpha)\) be the sum of the costs on good
edges and \(k_b(\alpha)\) the remaining sum.
Apply these weight ratios to (5) before summing over e.
With \(D=D(v)<1/3\) the comparison costs of K4b can be
chosen as
\[
    c_\alpha=(1-\rho^2D) k_g(\alpha)+(1-D)k_b(\alpha).         \tag{6}
\]
The large weight equivalence constants cancel in the
one-period proof of K4b. At \(\xi=0\) take (6) with
\(\rho=0\) directly by the free energies. The quadratic
loss on the well separated elementary excitations is
what permits the scaling in (1).

### 3. Full thermal upper

Put
\[
          z_g=e^{-q(1-\rho^2D)},\qquad z_b=e^{-q(1-D)} .
\]
From (1) and \(D<1/3\),
\[
 N z_g^4\to\lambda,\qquad
 V z_b^6\to0,\qquad V z_b^8\to0.                                \tag{7}
\]
Here \(q=(\log N-\log\lambda+o(1))/4\) and
\(q\rho^2\to0\). By K4b it suffices to bound the sum of
the comparison weights from (6), including the constant.

Apply K4a's injection to each physical basis index.
It gives a multiset of unoriented primitive cyclically
nonbacktracking walks. Every good component supplies
just its length-four square. Record these as a distinguished
subset of the N square types. Give each one weight
\(z_g^4\). Give every step of the remaining multiset
weight \(z_b\), since \(k_i\ge i\kappa\). This is an
upper on the comparison weight. Distinguishing the
good squares preserves injectivity on the decorated
images. Dropping restrictions on their subset contributes
at most \((1+z_g^4)^N\le\exp(N z_g^4)\).

For even \(L\ge6\) all remaining length-four
primitive words are square types and all longer words
have even length at least six. Call the latter long
words. In the remaining multiset, a square appearing
exactly once and conflicting with no **other remaining
square** must have a face meeting both it and a long
word at vertices. To see this, if this square does not
form a pure component, some other word touches it at
a vertex. Every traversal of every active edge occurs
in the multiset. A good component could not share the
vertex. If instead it forms a pure component, it was
not good, so it conflicts with another pure component.
The latter also cannot be good. Either way, without
a remaining square neighbor it must be near a long
word. This condition rules out treating all remaining
squares as an unrestricted gas at \(z_b^4\).

Here are uniform counting details. On the graph of
square types with adjacency given by conflict let A
be any fixed positive integer upper on its degree.
There is also an absolute \(C_0\) bounding the number
of square types marked by a vertex of a long word,
where marked means some face has that vertex and a
vertex of the square. For example one may use
\(C_0=12\cdot4\cdot12\) and \(A=4C_0\), as a vertex
is in twelve faces. Let \(y=z_b^4/(1-z_b^4)\), the
total weight of all positive multiplicities at a single
remaining square type. Decompose the occupied square
types into conflict-connected clusters.

1. A singleton of multiplicity at least two pays at
   most \(z_b^8/(1-z_b^4)\) after summing those
   multiplicities. Summing over possible sets of such
   singletons costs at most
   \(\exp(N z_b^8/(1-z_b^4))\).
2. At fixed long multiset of total length m, all
   singleton types of multiplicity one must be marked.
   They contribute at most \((1+y)^{C_0m}\).
3. Each cluster of r distinct types with \(r\ge2\)
   pays at most \(y^r\). There are at most
   \(N A^{2(r-1)}\) such connected sets, since the
   doubled traversal of a spanning tree visits the
   entire set. Dropping compatibility between sets
   gives at most
   \(\exp(N\sum_{r\ge2}A^{2(r-1)} y^r)\).

The log costs in items 1 and 3 are \(O(V z_b^8)=o(1)\).
For the second use \(z'=z_b(1+y)^{C_0}\) as the new
long-word price per step. The logarithm of the
unrestricted long-word multiset sum is at most
\[
        \sum_{n\ge6}6V5^{n-1}
                           \frac{(z')^n}{1-(z')^n}
                           =O(V z_b^6)=o(1).
\]
The crude rooted walk count suffices. Both geometric
series converge eventually since \(z_b\to0\).
Combining the bounds gives
\[
                  \limsup\log Z_p\le\lambda.                    \tag{8}
\]
At time \(2p\) the same estimate with both z values
squared gives \(Z_{2p}\to1\). No assertion about
occupation of a specific electric block by an interacting
eigenfunction is used here.

### 4. Fixed bands with a volume-independent perturbation disk

We need a lower bound on **actual** eigenvalue weights.
The mean excitation energy in each of finitely many
groups suffices. This avoids requiring a separation
between nearby momenta.

Fix \(j\ge1\). In units of \(\kappa\) choose real
numbers \(a_j,b_j\) in the intervals
\[
       4j-1<a_j<4j-\tfrac12,\qquad
       4j+\tfrac12<b_j<4j+1
\]
so that, for \(c=a_j,b_j\),
\[
      |k_\alpha-\kappa c|\ \ge\ \epsilon_j k_\alpha
                          \quad(\alpha\ne0).                    \tag{9}
\]
Here \(\epsilon_j>0\) depends only on j. The selected
numbers may depend on the temporal coupling. Indeed
\(k_\alpha/\kappa\ge|\alpha|\). Below \(4j+2\) all
possible normalized costs are determined by integer
partitions of degrees at most \(4j+2\), a bounded
number for this j, whatever the volume and t. In each
of the two intervals take the midpoint of a longest
remaining subinterval after those points are deleted.
This gives a uniform positive absolute distance, hence
a uniform relative distance up to \(4j+2\). Larger
costs automatically have a fixed relative separation.
This argument imposes no lower bound on the separation
of two costs **inside** the interval.

Work on the unweighted space X of K4b. Choose a small
complex disk \(|\xi|<v_j\) with \(v_j\le v\) and
\(D(v_j)<\min(\epsilon_j,1/2)\) in (5). The analytic ground-log
series and drift estimates apply in that disk. All
analytic operators below act at a fixed finite volume
and fixed t when applicable. Only the disk and the
normalized estimates need to be uniform.

**Wilson case.** Write \(v_\xi=e^{g(1-)}\) for the
centered logarithm's exponential in K3b, and
\(\Lambda_\xi=\exp(c(1))\) for the one-period scalar in
that note. For complex \(\xi\) these functions are still
analytic, \(v_\xi\) has inverse \(e^{-g(1-)}\) in the
graph algebra and \(\Lambda_\xi\ne0\). Equation (4)
of K3b and scalar restoration give
\(D(t)e^{sM}v_\xi=\Lambda_\xi v_\xi\) by the same
block computation, where \(s=\xi(1-e^{-4\kappa})/8\).
The quotient map is
\[
 U_\xi=\Pi\,\Lambda_\xi^{-1}v_\xi^{-1}
                  D(t)e^{sM} v_\xi\big|_X .                     \tag{10}
\]
The factors \(v_\xi^{\pm1}\) denote multiplication.
The full conjugated map fixes the constant, hence the
projection represents the quotient. This family is
analytic and compact. The diagonal \(D(t)\) is a
norm limit of finite-block truncations in the unweighted
Fourier space at finite L. It also maps that space
to the graph domain since \(k e^{-k}\) is bounded.

A nonzero eigenvalue \(\eta\) of (10) has its eigenvector
in the graph domain. Evolve it by the same ratio equation
as in K3b, with endpoint equal to \(\eta\) times the input
modulo constants. Choose any complex z with \(e^{-z}=\eta\)
and multiply the projected path by \(e^{z\tau}\). The
result x is periodic with
\[
        (\partial_\tau+K-z)x=\mathcal B(\tau)Kx .
\]
For \(\Re z=\kappa c\), \(c=a_j,b_j\), the periodic
inverse on each block has integrated norm at most
\(1/|k_\alpha-\Re z|\), by summing the past or future
exponential with its modulus. Equivalently,
\[
 \sum_\alpha |k_\alpha-\Re z|\int_0^1\|x_\alpha\|_1
       \le D(v_j)\sum_\alpha k_\alpha\int_0^1\|x_\alpha\|_1 ,
\]
where both integrals use phase measure. This contradicts
(9). Compactness now excludes spectrum on both circles
\(|\eta|=e^{-\kappa c}\), uniformly over the disk.

The Riesz projection of the annulus between these
circles has fixed finite rank \(m_j\) throughout the disk.
More explicitly integrate the resolvent around the
larger circle minus the smaller, both circles traversed
counterclockwise. The projection is analytic, and nearby
projections of norm difference below one have equal rank.
Its restricted determinant, the product of the enclosed
eigenvalues with algebraic multiplicity, is a nonzero
analytic scalar. This follows locally by using the
projection to carry a fixed basis onto the nearby
ranges. Changes of bases preserve the determinant.
Take its analytic logarithm on the disk with the real
initial value at zero. Put
\[
             D_j(\xi)=-\frac{\log\det(U_\xi|_{\rm band})}
                                  {m_j\kappa}.
\]
For large L the rank is positive by Section 5.
The real part of \(D_j\) lies between \(a_j,b_j\)
throughout the disk since every eigenvalue modulus is in
the annulus. This bound on the **real part** is uniform
even if \(\kappa\) grows and the radii become very small.

At real \(\xi\) this gives exactly the arithmetic mean
of \(\Delta/\kappa\) over the corresponding physical
band. Indeed X embeds in the Haar space modulo constants.
The full map in (10) is similar there to the symmetric
transfer divided by the leading eigenvalue and fixes
the vacuum line in the conjugated coordinates. Its
quotient has the other eigenvalues and no Jordan chains.
Every physical eigenfunction for a nonzero eigenvalue
is smooth. After the ground transformation and projection
it is in X as in K3b. Thus the band eigenvalues and
multiplicities agree in both spaces. The chosen logarithm
is real on the real segment by positivity and continuity.

**Hamiltonian case.** Use the analytic operator
\((I-\mathcal B)K/\kappa\) on X with domain that of K.
For each normalized spectral parameter z with real part
\(a_j\) or \(b_j\), the diagonal inverse followed by K
has norm bounded by (9), in the form
\(\|(K/\kappa)(K/\kappa-z)^{-1}\|\le1/\epsilon_j\).
Thus factoring the resolvent with the diagonal inverse
on the input gives a Neumann series, and the inverse is
compact. On horizontal lines of sufficiently large
imaginary part and real parts between \(a_j\) and
\(b_j\), the diagonal estimate is at most two.
Indeed split the normalized diagonal costs at
\(2b_j\) and use heights \(\pm 2b_j\). Below the split
use the vertical distance. Above it use the horizontal
distance. This explains the additional \(1/2\) in the
disk choice. There is no spectrum in this strip above
or below those heights. Use the resulting finite
rectangle for the band. Here \(D_j(\xi)\) is simply
the trace of the operator on this analytic finite-rank
projection divided by its rank. Again its real part lies
between the two chosen costs. At real \(\xi\) the
eigenfunctions correspond in both directions to those
of the self-adjoint Hamiltonian after ground
transformation modulo constants. A graph-domain
vector has two continuous derivatives at fixed volume
by K1, hence belongs to the Hilbert operator domain.
Genuine eigenfunctions are smooth. This also excludes
generalized eigenvectors in X at real coupling.

**Evenness and mean bound.** On each positive bond in
direction a from vertex x multiply by the central sign
\((-1)^{\sum_{d<a}x_d}\). This periodic sign for even L
reverses M and leaves the electric operator unchanged.
It intertwines the ground-log series at opposite
couplings, commutes with \(\Pi\) and conjugates the
operators in each band. Both definitions of \(D_j\)
are even, including the logarithm since the two branches
agree at zero. It follows uniformly that
\[
                D_j(\xi)=D_j(0)+O_j(|\xi|^2)
                         \quad (|\xi|\le v_j/4).                \tag{11}
\]
For completeness, on the circle of radius \(v_j/2\)
the positive-frequency coefficient of order n of
\(\Re D_j\) is half the Taylor coefficient times
\((v_j/2)^n\). Bound it by the supremum of the real
part in absolute value, and sum the resulting geometric
tail starting at order two. No estimate on individual
eigenvector conditioning enters (11).

### 5. Rank and lower thermal mass

At zero perturbation each label in the band of Section 4
satisfies \(|\alpha|\le4j\). Every connected physical
component has total twice-spin at least four. If there
are j components they must be vertex-disjoint elementary
fundamental squares and have exact normalized energy
\(4j\). For this assertion and the
rank count, take even \(L\ge4j+2\), excluding winding
components of the degrees in question. There are
\(N^j/j!+O_j(N^{j-1})\) such choices. Each square excludes
only a bounded number of choices meeting its vertices,
so the count of ordered tuples with a collision is
\(O_j(N^{j-1})\). There is one invariant per square, and
the components determine their union unambiguously.

All labels of degree at most \(4j\) with at most \(j-1\)
components together contribute \(O_j(N^{j-1})\) states.
A connected component at bounded degree can be counted
by a root and a bounded set of local shapes and labels,
using for example the walk construction of K4a. Its
dimension is bounded by \(4^{|\alpha|}\). These constants
can depend on j. It follows that
\[
         m_j=N^j/j!+O_j(N^{j-1}),\qquad
         D_j(0)=4j+O_j(1/N).                                   \tag{12}
\]
The same count below the lower boundary gives
\(O_j(N^{j-1})\) states there. This count persists at
real coupling by the variational continuity and boundary
exclusion of Section 4, as in K4b. The perturbation
preserves center sectors. A free label of nonzero flux
costs total degree at least L by K4a. Thus for each
fixed j the entire band stays neutral for all sufficiently
large L, by the same boundary argument in each sector.

Let \(A_{j,p}\) be the sum of \(e^{-p\Delta_i}\) in
this band. Using Jensen's inequality, (11) and (12),
\[
 \begin{aligned}
 A_{j,p}
 &\ge m_j\exp[-q D_j(\xi)]\\
 &\ge \left(N^j/j!+O_j(N^{j-1})\right)
        \exp[-4jq-O_j(q/N+q|\xi|^2)] .
 \end{aligned}
\]
Under (1) the two error terms in the exponent go to zero.
So the lower limit for each fixed j is at least
\(\lambda^j/j!\). Sum over the disjoint bands up to any
fixed J and include the vacuum. Then take J to infinity.
Together with (8) this proves (2).

For each fixed j the mass \(A_{j,p}\) must tend to exactly
\(\lambda^j/j!\). Otherwise along a subsequence a positive
excess in that band would contradict (8) after summing
enough of the other fixed lower bounds. This also shows
that the upper limit of the mass outside the vacuum and
the first J bands is at most the corresponding exponential
series tail. In particular the total nonneutral thermal
fraction vanishes. These statements do not require the
Riesz disk or a perturbation coefficient bound uniform
as \(j\to\infty\).

### 6. Distribution within a band and compression

For an excitation in band j put
\(x_i=p\Delta_i-4jq\). The arithmetic mean of \(x_i\)
in that band tends to zero by (11) and (12). The mean
of \(e^{-x_i}\) tends to one by the just proved limit
of \(A_{j,p}\) and \(m_j e^{-4jq}\to\lambda^j/j!\).
Consequently the mean of \(e^{-x_i}+x_i-1\) goes to
zero. For every \(\epsilon>0\) the ratio
\[
       \frac{|e^{-x}-1|}{e^{-x}+x-1}
\]
is bounded on \(|x|\ge\epsilon\), since the denominator
is positive there and the ratios at negative and positive
infinity tend to one and zero. On \(|x|<\epsilon\) the
numerator is at most \(e^\epsilon-1\). It follows that
the mean of \(|e^{-x_i}-1|\) tends to zero. In particular
**any** subset of a fixed band with a limiting count
fraction has the same limiting fraction of that band's
thermal mass. This is an averaged statement, allowing
exceptional levels.

For an ordered list of nonnegative eigenvalues the largest
trace on an R-dimensional subspace is the sum of the R
largest values. This follows by evaluating the diagonal
of the projection in the eigenbasis, with entries between
zero and one summing to R. The same optimum holds when
the transfer is first compressed and then raised to
positive power p, since every ordered Ritz value is at
most the corresponding full eigenvalue and the spectral
subspace attains equality.

If \(R\sim aN^j/j!\), the number of levels below band j
is negligible compared with R, and the first R levels
include a fraction tending to \(\min(a,1)\) of that
band. Each fixed higher band contributes vanishing
mass to such a rank since the ratio of counts goes to
zero. The remaining tail is made arbitrarily small by
Section 5. Dividing by \(Z_p\) proves (3). For fixed
positive R, the same argument covers every fixed
excitation band with a zero fraction and leaves only
the vacuum. The rank law is spectral and does not
construct an optimal tensor compression.

### 7. Interpretation of the crossover

For the specific trajectory (4), K3b Section 7 gives
\[
 \kappa=\frac{3}{2t}+O(t^{-2}),\qquad
 q=\tfrac34(\log p+b)+o(1),\qquad
 \xi=(4/3+o(1))st .
\]
Since \(N=24p^3\), this gives (1) with
\(\lambda=24e^{-3b}\), as claimed. In particular for
a fixed positive threshold \(1/d_0\) the limiting
comparison is strict on the passing side if
\(b>\frac13\log(48d_0)\), and strict on the failing
side for the opposite inequality. At equality the
limit alone does not decide the finite-size sign.
No specific finite p follows from this asymptotic
argument.

More generally, retaining the smallness hypothesis in
(1), if \(N e^{-4q}\to0\) then \(Z_p\to1\) and
\(H_p\to0\). If it tends to infinity, then both
\(Z_p,H_p\) diverge. For either statement compare at
fixed lattice and couplings to the real moment
\(p'=\log(N/\lambda)/(4\kappa)\) with fixed \(\lambda>0\).
The function \(Z_p\) decreases with p. Apply (2) at
\(p'\), and then let \(\lambda\) go to zero or infinity,
respectively. Use \(\log Z_p\le H_p\le2\log Z_p\).

A dilute collection of gauge excitations as a model for
low-temperature thermodynamics has a substantial history.
For SU(2) see Langelage, Münster and Philipsen,
[Strong coupling expansion for finite temperature
Yang-Mills theory in the confined phase](https://arxiv.org/abs/0805.1163),
Section 3.1, equations (29)–(30). The authors match the
first terms of the lattice free energy to a dilute gas of
glueball excitations. That observation and the underlying
strong-coupling expansion precede the present calculation.
The proof above uses a particular joint limit of the
couplings, spatial size and time. It uses the full
normalized spectrum and no extrapolation of a
finite-order pressure series.

## Not done / not checked

K1 at `4b15012d`, K3a at `e15b1d32`, K3b at `ff75f553`,
K4a at `d3d8bca5` and K4b at `4fc45061` are the relevant
inputs. Sol checked the packing, cluster mean and rank
steps on paper. A blinded Opus review of `b3b6aca4` reported
conditional acceptance with presentation clarifications.
This revision records the size and contour conditions,
real spectral powers and interpretation of the limit.
The source review is conditional on the indicated inputs.
It is independent of numerical measurements.

At (4) the dimensionless product \(st\) tends to zero.
This is a restrictive anisotropic path. Formula (2)
does not prove a continuum mass gap, a bound at fixed
nonzero magnetic product in the crossover window, or
the accuracy of a specific tensor network. The two
scales in (1) also differ from taking the thermodynamic
limit of local observables before considering a spectral
trace.

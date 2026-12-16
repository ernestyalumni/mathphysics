# YM-R428c K7. The first physical band controls the leading low-temperature pressure

## Proposed theorem

Use the physical SU(2) models of K5 on the periodic cubic
spatial graph of **even side \(L\ge6\)**, with fixed
spatial mesh and no spin cutoff. Put \(N=3L^3\), use
unscaled fundamental characters and write
\(M=\sum_P\chi_P/2\). The free cost of a label i on one
edge is \(k_i\), with \(\kappa=k_1\). Use

| Model | \(k_i\) | Signed parameter \(\xi\) | Period p |
|---|---|---|---|
| Rotor \(K-uM\) | \(i(i+2)/2\) | \(4u/3\) | real positive |
| Symmetric Wilson step \(e^{sM/2} e^{-K} e^{sM/2}\) | \(-\log(I_{i+1}(t)/I_1(t))\) | \(8s/(1-e^{-4\kappa})\) | positive integer |

Here \(t>0\), and K sums the link costs. Set
\(q=p\kappa\). Use the entire ordered physical spectrum
relative to the vacuum, with negative log ratios for
Wilson time. Include all center sectors. Denote by
\[
 Z_p=\sum_{i\ge0}e^{-p\Delta_i},\quad \Delta_0=0,\qquad
 B_p=\sum_{i=1}^{N}e^{-p\Delta_i}
\]
the full normalized trace and the contribution from
the first N excitations, respectively.

**Claim conditional on the input estimates below.**
For every \(\epsilon>0\) there are \(r_\epsilon>0\),
\(q_\epsilon<\infty\) and \(C_\epsilon<\infty\),
independent of L, p and t, such that for
\(|\xi|\le r_\epsilon,\ q\ge q_\epsilon\),
\[
       \boxed{\displaystyle
       |\log Z_p-B_p|\le C_\epsilon N e^{-(6-\epsilon)q}.}       \tag{1}
\]
In this range the first N excitations form a separated
neutral band. In particular, for \(0<\epsilon\le1\)
and a sufficiently small such radius,
\[
 \log(Z_p^2/Z_{2p})=2 B_p+O_\epsilon(N e^{-(6-\epsilon)q}).
                                                                    \tag{2}
\]
The estimate is for the **logarithm**. Even when \(B_p\)
is of order one, simply using \(Z_p\approx1+B_p\)
would lose the accumulated weight of several excitations.
Equations (1)–(2) allow a fixed nonzero interaction
inside the indicated small radius. This radius is an
existence bound and may be very small.

## Labels and inputs

**Conjectured** pending source review. This is a paper
argument. The proof uses the product estimates of K1
at `101f71bf` and K3a at `92d59987`, the Wilson
ground recursion at `4ea6a8a2`, and the path and
ordered-energy estimates of K4b at `799e8240`.
The uniform estimates on arbitrary subsets of the
spatial edges are derived here. K5 and K6 are not
inputs. The time convention is important to the
cyclic proof. It does not continue a Wilson path
integral to noninteger p.

## Evidence

### 1. Subgraphs and a positive bound before the sums over faces

Let E be an arbitrary subset of the spatial edges. Keep
all vertices, the edges in E and **precisely** the faces
with all four edges present. Use gauge invariance at
every vertex with the remaining variables. The physical
Fourier space identifies with the corresponding subspace
of the full torus by putting label zero on missing edges.
Haar constants, dimensions, link costs, embeddings of
the surviving matrix coefficients and the black-to-white
orientations agree. Write \(Z_E,B_E\) for the two
traces on E, with the number of complete faces \(n_E\)
replacing N in \(B_E\). In this note the time p is
implicit in those symbols. In particular
\(Z_\varnothing=1,\ B_\varnothing=0\).

We need a bound even on E with no spatial symmetries.
Let \(\mathcal A\) be the sum of the trace norms of
physical Fourier coefficient matrices. For the projected
ratio to the ground function, with the constant removed,
write the evolution as in K4b,
\[
        y'=-Ky+\mathcal D_\xi(\tau)Ky.
\]
The rotor has constant drift, and in Wilson time the phase
is periodic with period one, with the kick canceled.
For each input block \(\beta\), cost \(k_\beta\),
the following is available at a fixed disk radius \(v>0\),
uniformly in E, t and phase. Decompose the drift by its
order \(n\ge1\) in \(\xi\), the ordered ancestral faces,
the intermediate blocks of the log recursion and its
multilinear operations. Index these terms by a, with
\(n(a)=n\), and write the individual maps as \(D_a\).
For every input x in the block,
\[
 \sum_a v^{n(a)}
    \sum_\gamma \|(D_a Kx)_\gamma\|_1
              \le \delta k_\beta\|x\|_1,\qquad
                   \delta=\delta(v)\longrightarrow0.           \tag{3}
\]
The sum of output norms is taken on the **same input**.
One need not bound the sum of the operator norms
between all pairs of blocks.

Here are details establishing (3). For the rotor
use the fixed point \(g=K^{-1}\Pi(uM+\Gamma(g,g)/2)\)
of K1. For Wilson use K3b (5) with the periodic scalar
inverse on every nonconstant block and the phase norm
of K3b §2. Denote by \(\|\cdot\|_\pi\) that projective
norm, or the ordinary matrix trace norm for the rotor.
At each order keep the **list** of individual log
terms, with scalar factors, prior to addition within a
label. A leaf prescribes a face. A merge prescribes
the defect order and common edge, its incoming block
terms and an outgoing block, followed by the free
inverse and constant removal. Include the factorial
in each merge. These are finite lists at fixed order
and graph. Keep each multilinear defect intact.
In particular there is no triangle estimate on separate
divergent jump integrals in K3a.

On the full periodic graph let
\[
 b_{n,e}=\kappa^{-1}
      \sum_{\text{order }n\text{ terms }h}
           k_{\beta(h)_e}\|h\|_\pi ,
\]
where \(\beta(h)\) is the output label. These positive
sums are the same at each e. Indeed spatial symmetries
permute the lists, and a color reversal is a simultaneous
inversion of every oriented coordinate. This preserves
the norms by the full transpose argument of K1.
In the Wilson defect the individual **edge** map is
covariant because its expanded form uses products and
central electric multipliers. Equivalently use inversion
symmetry and centrality of the radial kernels. No
singular-value decomposition or choice of optimal phase
decomposition has to be included in the list.

The first-order value \(b_{1,e}\) equals one. Both
logs have first term \(M/8\) in the variable \(\xi\),
with an additional scalar \(e^{-4\kappa\tau}\) of
supremum one for Wilson time. Each incident face gives
\(4/16\) to the normalized link budget, and there are
four. At a merge of arity a, the sum over output
blocks before applying the inverse is bounded, for
one tuple of input terms at edge e, by
\[
          c_a\kappa^{1-a}
          \prod_{j=1}^a k_{\beta_j(e)}\|h_j\|_\pi .
\]
This is the one-edge estimate in K1 or K3a with the
phase argument of K3b §2. Take \(c_2=1\), all higher
coefficients zero for the rotor, and for Wilson take
\(c_3=2,\ c_a=2^{a-3}\) at \(a\ge4\), using \(\theta\le2\).
The factorial is charged separately. After the inverse,
weighting each output by its total electric cost costs
at most one. Sum over the N choices of e at the merge
and divide by \(N\kappa\) to bound the common per-edge
value of the next order. The independent choices of
input terms now multiply their positive sums. Thus
\(b_{n,e}\) is bounded by the nth coefficient of
\[
 r(v)=v+F(r(v)),\qquad F(x)=\sum_{a\ge2}c_a x^a/a!.
\]
The branch at zero is analytic with nonnegative
coefficients. Either use the Wilson constants for both
or the separate rotor series.

On E the list is exactly the sublist using available
faces and links, after trivial embedding. Each local
defect requires its common link to be active, and
the free inverse on each block has the same scalar
as on the full graph. Thus no link budget increases.
The bounds establish absolute convergence on E by
summing the link budgets. The drift is the derivative
of the nonlinear term with one slot occupied by the
ratio input. Use the one-edge bound again, the
remaining budgets just proved and then sum
\(k_{\beta_e}\) over e. This gives (3) with
\(\delta=F'(r(v))\). In the rotor convention this
uses \(1/\kappa=2/3\). An estimate only after
cancellation on the transitive graph would not have
justified deleting the absent face assignments.

Consequently the analytic ground logarithms and
the identification with the true vacuum and spectrum
for real couplings apply on each E. The product algebra,
constant projection, scalar restoration and regularity
arguments of K1 and K3b work verbatim on the remaining
finite product. For instance the Wilson kernel before
restriction has strictly positive smooth density and
the real constructed eigenfunction is positive. For
the rotor it is a positive eigenfunction of the
elliptic Hamiltonian. The constant-only physical space
is allowed, with empty excitation list.

### 2. A uniform analytic first band and a coarse estimate above it

It suffices to treat \(0<\epsilon\le1\). Put
\(\gamma=\epsilon/8\) and take v sufficiently small
that \(\delta<\gamma/16\) on a slightly larger disk
as well. A nonempty physical label has even total
twice-spin \(d_\beta\) by bipartite parity. Its
active graph contains a cycle. Thus \(d_\beta\ge4\)
and \(k_\beta\ge\kappa d_\beta\). At degree four
there is just a fundamental elementary square and a
one-dimensional intertwiner space, since \(L\ge6\).
Every other excitation costs at least \(6\kappa\)
at zero interaction.

On the constant-free Fourier space use the rotor
contour in normalized energy on the rectangle with
vertical sides \(4\pm\gamma\) and imaginary parts
\(\pm8\). For the Wilson quotient use the annulus
between radii \(e^{-\kappa(4+\gamma)}\) and
\(e^{-\kappa(4-\gamma)}\). The whole complex disk
has no spectrum at the boundaries. For the rotor
this follows by the diagonal relative Neumann
test with (3), since the relative distance on the
vertical sides is at least \(\gamma/4\) on cost four
and at least \((2-\gamma)/6\) for higher costs.
The horizontal sides have a bound using the vertical
distance up to cost 16 and the real distance above
16. For Wilson the quotient evolution is compact and
a nonzero eigenvalue on a boundary would give a
periodic solution after multiplying the path by
\(e^{z\tau}\), with \(\Re z=\kappa(4\pm\gamma)\).
The diagonal periodic inverse on each block has
integrated norm at most \(1/|k_\beta-\Re z|\), by
summing the past or future exponential. Applying
(3) in the integrated sum norm yields the same
contradiction. This uses analytic scalar restoration
at finite graph as in K3b.

The resulting group has rank \(n_E\) by continuation.
Define \(B_E(\xi)\) analytically by taking the trace
of the restricted exponential on the rotor contour
or the restricted pth power in the Wilson annulus.
The operator on the Riesz range is finite dimensional.
The trace is analytic by local analytic changes of
coordinates on this range and obeys
\[
                 |B_E(\xi)|\le n_E e^{-(4-\gamma)q}
                              \quad (|\xi|\le v).                \tag{4}
\]
Only algebraic multiplicities and eigenvalue location
enter this bound.

For real couplings, the first \(n_E\) energies lie
between \(4\kappa(1-\delta)\) and \(4\kappa(1+\delta)\).
All others are at least \(\Omega=6\kappa(1-\delta)\).
Indeed the first lower uses (3) and contraction as in
K4b. The open interval between the stated upper and
\(\Omega\) is excluded by the same relative test, and
the ordered levels are continuous from zero coupling.
The sector of each first-band state on the full torus
is neutral as at zero coupling. Products of two nonvacuum
components are well above this first band.

A coarse bound will be applied even on very small
subgraphs. For \(m\ge1,\ |E|\le m,\ q\ge q_0\),
\[
       0\le Z_E-1-B_E
                   \le C^m e^{-(6-\gamma)q}.                    \tag{5}
\]
In fact apply the ordered positive-part argument of
K4b §5 with \(\delta_P=\delta_Q=\delta\). The sum
over the excited states above the band is bounded
by the free higher sum at price \(1-\delta\), plus
\(8 n_E q\delta e^{-6(1-\delta)q}\).
For clarity, below \(\Omega\) both higher positive-part
sums are zero. Above it subtract the true low terms
from the full comparison and pay at most
\(8 n_E\kappa\delta\) for their deviation from the
low comparison terms. Integration against
\(p^2 e^{-pz}\,dz\) gives this correction. When
\(n_E=0\) use the full comparison directly.

For the dimension estimate use
\(m_\beta\le\prod_{e\in E}(\beta_e+1)^2\).
For every \(d_*\ge4\),
\[
 \sum_{\beta:\ d_\beta\ge d_*}
      m_\beta e^{-(1-\delta)q d_\beta}
      \le C^m e^{-(1-\gamma/8)q d_*}.                           \tag{6}
\]
Spend at least \(\gamma/16\) of the exponent per
link label on the product of the convergent one-edge
sums for \(q\ge q_0>0\). For \(d_*=6\) this absorbs
the free higher sum in (5). Also \(n_E\le |E|\)
by counting incidences, and the small exponential
margin absorbs the factor q in the correction.
Throughout, constants can depend on \(\epsilon\)
and may be enlarged. They are independent of the
chosen subgraph, of t and of the number of steps.

### 3. Closed histories and edge inclusion–exclusion

For a nonempty edge set F of size m define
\[
 w_Z(F)=\sum_{E\subseteq F}(-1)^{m-|E|}Z_E,\qquad
 w_B(F)=\sum_{E\subseteq F}(-1)^{m-|E|}B_E .
\]
Set \(w_Z(\varnothing)=1,\ w_B(\varnothing)=0\).
In \(w_Z(F)\) for nonempty F one may replace
every \(Z_E\) by \(Z_E-1\).

We prove that for **any fixed \(D>1\)** one can
decrease the coupling radius and increase the lower
bound on q so that
\[
     |w_Z(F)|+|w_B(F)|
         \le C_D D^{-m} e^{-(4-\gamma)q} .                      \tag{7}
\]
Here the constants are independent of the size and
shape of F. The separate proof for \(w_B\) is in §4.

For \(Z_E-1\) take the Duhamel expansion in the
constant-free ground coordinates over time p, with
the drift decomposed as in (3). A term under the
trace is a closed sequence of nonconstant Fourier
labels with diagonal free propagators and drift
insertions. Its order is the sum of the orders at
the insertions. For a fixed input block the norm
integral \(\int_0^p\|K e^{-wK}x\|\,dw\) is bounded
by \(\|x\|\). On the full sum space the same holds
by block addition, and the Volterra series for \(Ky\)
converges in integrated norm by (3). Its endpoint
gives the required expansion on finite inputs. At
real coupling the Hilbert realization is trace class
by the free spectrum and bounded perturbation or
multipliers. Taking its quotient trace removes
exactly the constant. Finite Fourier diagonal
blocks have the same traces in both norms.

The absolute sum of closed history traces, charging
\(v^n\) at order n and restricting every intermediate
label to \(d_\beta\ge d_*\), is bounded by (6).
Here are the steps of the cyclic argument for this
restriction. For each history, split the free rate
into \(\delta k_\beta\) and \((1-\delta)k_\beta\).
For the latter use convexity to bound its integrated
exponential by
\[
  \frac1p\int_0^p e^{-(1-\delta)p k_{\beta(w)}}\,dw .
\]
Cut the trace at the indicated w, using cyclicity
also for rectangular block products, and rotate the
ordered jump times modulo p. At fixed cut and jump
count this is a bijection piecewise by translation
and permutation with absolute Jacobian one. Keep
the actual phases in the drift. An integer number
of Wilson periods makes these a common periodic
time history, and (3) holds at every phase. The
restriction on all intermediate blocks is invariant
under the cut.

From the cut to the endpoint sum all paths with
the first part of the rate, starting at a fixed vector
and retaining even paths that do not return. The sum
of ending norms is bounded by the starting norm.
For an interval of duration T and initial cost k
use induction on a maximum jump count. The no-jump
factor \(e^{-\delta k T}\) plus the first-jump
integral \(\int_0^T \delta k e^{-\delta k w}\,dw\)
is one by (3), even with the expanded choices of
insertion. Omitting disallowed blocks can only
reduce that upper. Pass to the increasing limit
of the sums of norms. In each initial block of
dimension \(m_\beta\) use a norm-one basis with
norm-one coordinate functionals, obtained by maximizing
the absolute determinant of a tuple of unit vectors.
The sum of absolute returning traces thus costs at most
\(m_\beta\) before the other exponential. This proves
the asserted bound using \(k_\beta\ge\kappa d_\beta\).
The no-jump diagonal history is included. This argument
also justifies absolute trace summation, as in K4b §6.

At order n, a history depends only on its active links
at **any one cut** and at most \(4n\) more links from
its n ancestral faces. Indeed outside those faces
each label is unchanged. All scalar free multipliers
and projections are the same under trivial extension.
The invariant spaces at common vertices are identical
after adjoining trivial factors. Thus the history is
present with the same trace in every subgraph containing
its required links. If at any cut
\(d_\beta<m-4n\), its required links form a proper
subset of F, so it cancels in \(w_Z(F)\) by the
binomial identity. The histories removed at this step
have bounded labels at fixed order, since crossing each
insertion can enlarge total degree by at most four
times its order. The cancellation therefore involves
only finite block sums at each such order. No counting
of all choices of a low cut is needed. After the
cancellation we apply the absolute estimate to the
remaining histories in each subgraph.

For orders \(n<m/8\) use \(d_*=\max(4,m/2)\) in
(6). The resulting bound is
\[
       (2C)^m e^{-(1-\gamma/8)q\max(4,m/2)} .
\]
The excess exponent over \((4-\gamma)q\) is at
least \(\gamma mq/16\). Increase \(q_0\) to obtain
the desired \(D^{-m}\). For \(n\ge m/8\) use (6)
with \(d_*=4\) and gain \((|\xi|/v)^{m/8}\) by
shrinking the coupling disk. This absorbs both
\((2C)^m\) and the desired \(D^m\). This proves
the \(w_Z\) part of (7).

### 4. Support of first-band coefficients

For a fixed E let \(T_E(\xi)\) be the operator
given by the contour integral of the resolvent times
the stated heat function on the first group in §2.
Use the difference of two circles in Wilson time.
This is analytic of finite rank at most \(n_E\) on
the disk, with trace \(B_E\). Its nth coefficient
has trace equal to the nth coefficient of \(B_E\).
For example, near zero factor \(T_E(\xi)\) through
a fixed \(n_E\)-dimensional space by the analytic
Riesz frame and its analytic left inverse. Expand
both factors and cycle the resulting finite-rank
terms. This justifies the trace identity even though
individual rotor resolvents need not be trace class.

To compute diagonal blocks of this coefficient,
expand their **matrix elements** in the resolvent
formula at zero. The free resolvents are diagonal in
the labels. Every product term in order n uses n
ancestral faces as in §3. For the rotor this is the
relative Neumann expansion of the resolvent. For
Wilson, each coefficient of the one-step map is
first given by the one-period Duhamel paths of §3,
then placed between the free resolvents. At fixed
graph and t the norm-analytic expansion about zero
on each compact contour is valid in a neighborhood
of zero. No radius for this last Neumann expansion
uniform in the smallest Wilson eigenvalues is needed.
The uniform disk for the **trace** came from §2.
At fixed order and fixed input only finitely many
labels can occur along these paths.

The contour integral vanishes unless a free resolvent
in the product acts on a fundamental square. Otherwise
the scalar integrand for that path is analytic across
the selected group, or on the whole closed annulus
in Wilson time. Since at such a square the degree
is four, every label in a surviving term has degree
at most \(4+4n\), and the required links number
at most \(4+4n\). In particular only finitely many
diagonal blocks can contribute. Equivalently one
can compute the trace of each finite-rank coefficient
by truncating the diagonal to bounded label degree
and taking the limit. The partial block projections
are uniformly bounded and converge strongly on the
sum space. The log and drift construction ensures
the same terms under trivial extension of the graph.
It follows that
\[
                 [\xi^n] w_B(F)=0\quad\text{if }4+4n<m .
\]
For \(m\ge8\) every surviving order has \(n\ge m/8\).
Use (4), the bound \(n_E\le m\), and Cauchy's
coefficient estimate on the v circle. At
\(|\xi|\le v/2\) this gives
\(2^{m+1}m e^{-(4-\gamma)q}(|\xi|/v)^{m/8}\).
Reducing the coupling radius again gives (7), with
a fixed prefactor for the finitely many smaller m.

### 5. Recovering the logarithm

By inclusion–exclusion on subsets, \(Z_E\) equals the
sum of \(w_Z(F)\) over \(F\subseteq E\). When edge
sets have disjoint vertex sets, their physical spaces,
operators and vacuum normalizations factor. For the
union the normalized trace multiplies. The first-band
trace adds by §2, since an excitation on two components
costs at least \(8\kappa(1-\delta)\). Thus \(w_Z\)
multiplies over the vertex-connected components of F,
and \(w_B\) vanishes if F has at least two such components.
Writing \(\mathcal C\) for all nonempty connected edge
sets in the graph,
\[
   Z_p=\sum_{\text{vertex-disjoint families in }\mathcal C}
                \prod_F w_Z(F),\qquad
   B_p=\sum_{F\in\mathcal C} w_B(F).                             \tag{8}
\]
In particular the first sum has a term one for the
empty family. Gauge projection at a vertex with two
incident active components would not factor, hence
the vertex restriction.

The number of connected sets of m edges containing
a fixed vertex is at most \(6^{2m}\). Traverse the
edges of a doubled connected graph from the root,
recovering the set from the walk. Also the number
of incident vertices \(|V(F)|\) is at most \(m+1\).
Choose D large enough that (7) implies
\[
    \eta=\sup_x\sum_{\substack{F\in\mathcal C\\x\in V(F)}}
                  |w_Z(F)|\,e^{|V(F)|}
         \le C'_D e^{-(4-\gamma)q}.
\]
Increase \(q_0\) until \(\eta<1/8\).

Here is a direct estimate for the signed weights
in (8). For a vertex subset A let \(\mathcal Z(A)\)
be the family sum allowing only \(V(F)\subseteq A\).
For \(x\in A\) the ratio
\(R(A,x)=\mathcal Z(A)/\mathcal Z(A\setminus\{x\})\)
obeys
\[
 R(A,x)=1+\sum_{\substack{x\in V(F)\\ V(F)\subseteq A}}
     w_Z(F)\frac{\mathcal Z(A\setminus V(F))}
                   {\mathcal Z(A\setminus\{x\})}.
\]
Induct on \(|A|\) starting from \(\mathcal Z(\varnothing)=1\).
If all previous ratios are within \(\eta\) of one,
the quotient in each summand is a product of
\(|V(F)|-1\) reciprocal previous ratios, of modulus
at most \(e^{2\eta |V(F)|}\). Hence
\(|R(A,x)-1|\le\eta\), establishing the induction
and nonvanishing. That same quotient differs from
one by at most \(2\eta |V(F)|e^{2\eta |V(F)|}\),
by telescoping its product or summing logarithms.
Therefore each \(\log R(A,x)\) differs from the
sum of the allowed weights through x by \(O(\eta^2)\),
using \(n e^{2\eta n}\le C e^n\) and the quadratic
Taylor error in the log. On deleting vertices in
any order, each connected set is counted once.
All ratios are positive for the real weights here.
We get
\[
       \left|\log Z_p-\sum_{F\in\mathcal C}w_Z(F)\right|
               \le C N\eta^2 .                                \tag{9}
\]

Finally (5) gives on each nonempty F
\[
        |w_Z(F)-w_B(F)|\le C_1^m e^{-(6-\gamma)q}.
\]
The constant one cancels by inclusion–exclusion.
This upper by itself need not be summable. Take its
power \(1-\theta\) times the power \(\theta\) of
(7), with \(\theta=\epsilon/8\). The result is
\[
 |w_Z(F)-w_B(F)|
 \le C_D^\theta
       (C_1^{1-\theta}D^{-\theta})^m
              e^{-(6-\gamma-2\theta)q}.                        \tag{10}
\]
The constant \(C_1\) was chosen **before** D,
from the disk at the start of §2. Increase D so
that \(36 C_1^{1-\theta}D^{-\theta}<1/2\), taking
the smaller coupling and larger q from §3–4 as needed.
Summing (10) over connected F costs at most
\(O_\epsilon(N e^{-(6-\epsilon)q})\), since
\(\gamma+2\theta<\epsilon\). The error in (9)
has exponent \(8-2\gamma\). This proves (1).
For (2) use \(B_{2p}\le N e^{-8(1-\delta)q}\)
and apply (1) also at \(2p\).

### 6. Consequences for the omitted thermal weight

For example, suppose \(q\to\infty\) within the fixed
small radius and \(B_p\to\mu<\infty\). The lower
\(B_p\ge N e^{-4(1+\delta)q}\) gives
\(N e^{-(6-\epsilon)q}\to0\) when \(0<\epsilon\le1\).
Consequently \(Z_p\to e^\mu,\ Z_{2p}\to1\).
The best possible rank \(1+N\), containing the
vacuum and the full first band, then loses the
fraction
\[
                   1-(1+\mu)e^{-\mu}+o(1).
\]
A fixed positive rank retains only \(e^{-\mu}+o(1)\)
since each nonvacuum weight tends to zero. A concrete
truncated tensor can lose additional weight. These
statements require neither the K6 finite-\(\sigma\)
scaling nor a noninteracting assumption inside any
higher group. Conversely (1) alone does not provide
the distribution of those higher groups.

## Context and limits

The gas interpretation of the leading thermal pressure
is classical. For lattice gauge theory see
[Langelage, Münster and Philipsen, §3.1](https://arxiv.org/abs/0805.1163).
The argument here uses the exact first group of the
physical spectrum at the same spatial volume as the
thermal trace. It uses connected edge sets and a
small-activity expansion, with the larger omitted
energy obtained separately from the ordered spectrum.
It makes no uniqueness or priority claim.

A separate Sol paper pass checked the dependence on
positive pre-summation budgets, support at an arbitrary
cut, finite-rank contour traces, additivity and the
signed deletion ratios. Cross-family source review is
pending. The constants can deteriorate rapidly when
\(\epsilon\) is decreased. No particular nonzero
experimental coupling is certified by this proof as
written. It gives no spatial continuum estimate or
weak-coupling isotropic bound.

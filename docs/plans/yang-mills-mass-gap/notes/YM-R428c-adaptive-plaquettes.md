# YM-R428c K5b. A vacuum-adapted plaquette basis attaining the thermal rank law

## Result

Use the two fixed-spatial-mesh problems and notation of
K5 at `2609cd03` on even periodic spatial cubes. Let
\(N=3L^3,\ q=p\kappa\), and suppose
\[
 |\xi|^2\log N\to0,\qquad N e^{-4q}\to\lambda\in(0,\infty).
                                                               \tag{1}
\]
The rotor has \(\kappa=3/2,\ \xi=4u/3\) for the dimensionless
Hamiltonian \(H=K-uM\). For Wilson time write
\(T=hDh,\ h=e^{sM/2},\ \kappa=-\log(I_2(t)/I_1(t))\)
and \(\xi=8s/(1-e^{-4\kappa})\).
Use \(p>0\) for the rotor and \(p\ge2\) for Wilson here.
The Wilson temporal coupling t is positive and may vary.
Define
\[
 A_p=e^{-p(H-E_0)}\quad\text{or}\quad (T/\lambda_0)^p
\]
on the whole physical space, with true ground energy
\(E_0\) or vacuum eigenvalue \(\lambda_0\).

**Proposed construction, conditional on the input results
listed below.** Fix an integer d. Use all collections S
of at most d vertex-disjoint elementary squares. There is
one neutral column per S. Let
\(\chi_S=\prod_{P\in S}\chi_1(U_P)\) and
\(\psi=e^g/\sqrt{\cal Z}\) be the unit positive vacuum,
with g the centered log vacuum. Let \(g_S\) be the sum
of the Fourier blocks of g whose nonzero labels touch
at least one **link** in S. Use
\[
                   v_S=\psi\,\chi_S\,e^{-2g_S}.                 \tag{2}
\]
The vacuum is \(S=\varnothing\). The factor \(e^{-2g_S}\)
reverses the sign of the touching log terms in this
column. Its purpose is to remove a background overlap
that can add up across many different placements.
Section 6 gives a finite polynomial and spin-projected
version that uses only coefficients from the local
recursion and no known eigenvector or eigenvalue as input.

For fixed \(1\le j\le d\), keep all columns of size
below j and any asymptotic fraction \(b\in(0,1]\) of
the size-j columns. Compress H or T **once**, using
the orthogonal projection onto this span, and then
apply the heat function or the power p to the compression.
The trace divided by the original trace tends to
\[
 e^{-\lambda}
 \left(\sum_{l=0}^{j-1}\frac{\lambda^l}{l!}
                  +b\frac{\lambda^j}{j!}\right).               \tag{3}
\]
This attains the best-rank limit in K5. In particular
all sizes through d suffice to retain the Poisson
probability through d. The uncompressed set of flux
sectors is used for the denominator. Each individual
finite basis here is neutral.

There is also a statement about **the thermal operator**.
With all sizes through d,
\[
 \lim_{d\to\infty}\limsup_{L\to\infty}
 \left\| A_p-\sum_{|S|\le d} e^{-4q|S|}
                         |v_S\rangle\langle v_S|\right\|_1=0 . \tag{4}
\]
Here the norm is the Hilbert-space trace norm. In (4)
one may use the finite columns of §6 with the same
common scale. For a density matrix one can normalize
the sum by its own trace, canceling that scale.
The first gap in the compressed model, when at least
one singleton is included, differs from the full gap
by \(o(1/p)\) in the same scaling.

The finite recipe uses degrees and twice-spin cutoffs
\(O_d(1+\log N/\log(1/|\xi|))\) on the scale of each
link after projection. The radius of the local factors
can also grow. This is an existence and approximation
bound. It gives no efficient upper bound on the cost
of contracting the whole tensor network.

## Labels

**Conjectured** for this analytic argument, conditional
on K1, K3a, K3b, K4a, K4b and K5 in the respective
settings. **Inconclusive** for the spatial continuum
and for practical contraction complexity.

## Evidence

### 1. The local information about the ground state

An exponential vacuum and linked gauge excitations have
a long history. Examples include the
[shifted coupled-cluster method](https://arxiv.org/abs/hep-lat/9212025)
and [Hamiltonian SU(2) glueball calculations](https://doi.org/10.1103/PhysRevD.65.094511).
Here we use the convergent log bounds of K1 and K3b,
with a specific conditional correction in (2) and a
comparison of the repeated compression to the full
thermal trace.

Take the physical Fourier norm \({\cal A}\) of K1 with
all links oriented from black to white. Include the
Haar constant. For \(|\alpha|=\sum_e\alpha_e\) and
\(m\ge0\) also put
\[
       \|f\|_{[m]}=\sum_\alpha (1+|\alpha|)^m
                               \|C_\alpha(f)\|_1 .
\]
The matrices in this norm include all dimension factors.
These norms are submultiplicative by the same trace-norm
pinching as in K1, since an output degree is at most the
sum of the input degrees. They control the supremum norm.
Write K also for the free Wilson logarithm \(-\log D\)
in the Wilson setting. In both cases
\[
      \|K f\|_{\cal A}\le C\kappa \|f\|_{[2]} .                \tag{5}
\]
For Wilson use K3a's bounds on
\(L_i-L_{i-1}\) by \(\operatorname{arsinh}((i+1)/t)\)
above and \(\kappa\ge\operatorname{arsinh}(3/(2t))\).
Concavity gives \(L_i/\kappa\le C i^2\) for \(i\ge1\).
For the rotor (5) follows immediately from the Casimir.

In K3b's phase convention the log in (2) is
\(g=g(1-)+sM/2\), using the phase-dependent log on
the right, since T is symmetric. The K1 log needs
no phase shift. Write \(g=\sum_{n\ge1}\xi^n g_n\).
For both settings there are absolute constants \(v>0,C\)
such that, for every link e,
\[
 \sum_{n\ge1} v^n
    \sum_{\alpha:\alpha_e>0}\|C_\alpha(g_n)\|_1
                  \le C .                                      \tag{6}
\]
For K1 use transitivity, the per-link graph budget
and \(k_i\ge\kappa\) at nonzero labels. For K3b
evaluate the time norm at \(1-\), include the stated
first-order correction and take the uniform small
disk of K5 §1. The lowest coefficient of g is a
multiple of M. The same estimates apply to \(g-sM/2\).

Every block at order n has degree at most \(4n\)
and lies on a connected union of at most n ancestral
squares, allowing repetitions. The first assertion
follows by fusion. For connectedness start with the
squares. Every nonlinear merge has a contributing
common link on which all inputs are active, by the
gradient product in K1 or the individual differences
in K3a. The inverses, projections and time integrals
do not enlarge supports. Thus the ancestral unions
join there, even if some final labels cancel.
This proves the assertions inductively for each
surviving label. A single label may have several
histories. The degree and radius bounds hold for
each and the norm estimate (6) uses the **combined**
coefficient. In particular, for every fixed m the
sum on labels touching any one edge, now including
the factor \((1+|\alpha|)^m\), is \(O_m(|\xi|)\)
at \(|\xi|\le v/2\). Constants below may depend
on d and the fixed choice of norm exponent. They
are independent of L, t and p.

### 2. A uniformly conditioned Gram matrix

In what follows the same symbol S denotes a collection
and, in link restrictions, its union of links. Each
square in a collection is a distinct connected component
of that union. Distinct collections have different
binary link labels and \(\|\chi_S\|_2=1\). Indeed
each individual square holonomy is Haar and the link
sets are disjoint. Use any subset of the proposed
collections. Let V have columns (2), \(G=V^*V\) and
let the matrix norm for coefficient columns in this
section be the induced \(\ell^1\) norm.

For two collections S and R separate g into blocks
touching neither set, just one, or both. The exact
identity is
\[
       G_{SR}=\frac1{\cal Z}\int \chi_S\chi_R
                       e^{2g_{\rm neither}-2g_{\rm both}} .
                                                               \tag{7}
\]
No independence of neighboring plaquette values under
the interacting vacuum has been used. In particular
the vacuum column has norm one and is already orthogonal
to all the others. We claim
\[
 \|G-I\|_{\ell^1\to\ell^1}=O_d(|\xi|),\qquad
               G_{SS}=1+O_d(|\xi|^2).                          \tag{8}
\]
For the diagonal, hold the other links fixed. In
the denominator the conditional integral over S is
\(\int_S e^{2g_S}=1+O_d(|\xi|^2)\) because all its
nonconstant blocks touch S. In the numerator it is
\(\int_S\chi_S^2 e^{-2g_S}=1+O_d(|\xi|^2)\).
The linear term integrates to zero because each first-order
face in \(g_S\) uses some link of S once and
\(\chi_S^2\) is even in that link. The quadratic
remainders are uniform in the fixed boundary by (6).
The same factor \(e^{2(g-g_S)}\) multiplies both.

For a fixed S sum off-diagonal entries in absolute
value over R. The term without any block from
\(g_{\rm both}\) in the expansion of (7) vanishes.
Indeed \(g_{\rm neither}\) is independent of all
S and R links, and the Haar labels differ.
At order k in this exponential choose k individual
Fourier blocks \(\alpha_1,\ldots,\alpha_k\) of g,
each touching S. Every square of R must share a
link with S or one of the chosen blocks. Otherwise
integrating out a link of that square gives zero.
For fixed selected blocks the number of possibilities
for R of size at most d is therefore bounded by
\[
          C_d\left(1+\sum_l|\alpha_l|\right)^d
             \le C_d\prod_l(1+|\alpha_l|)^d .
\]
There are only four elementary squares through each
link. We may sum over more choices of the blocks by
requiring only that they touch S. The integral of
\(e^{2g_{\rm neither}}/{\cal Z}\) costs at most
\(e^{O_d(|\xi|)}\) by (6), independently of the
choices of R. Bound the characters by \(2^{2d}\)
in product and each Fourier block by its trace norm.
Summing over the blocks and then over \(k\ge1\)
gives \(O_d(\sum_{k\ge1}(C_d|\xi|)^k/k!)=O_d(|\xi|)\).
Symmetry gives the column bound too. This argument
counts the **touching** terms in (7). An estimate
of every pair separately by \(O(|\xi|)\) would
not suffice.

Consequently G is invertible for all sufficiently
large L. Put \(J=G^{-1/2}\) and \(o_S=(VJ)_S\).
The binomial series in the stated induced norm gives
\[
 \|J-I\|_{\ell^1\to\ell^1}=O_d(|\xi|),\qquad
                 J_{SS}=1+O_d(|\xi|^2).                         \tag{9}
\]
The same diagonal estimate follows because the
linear term in that series has the diagonal of
\(G-I\) and all later orders together cost
\(O_d(|\xi|^2)\). These statements hold for
the full family and every subfamily with the same
constants. All the functions are physical and
center neutral by the gauge and seam symmetries of
the log, the label projections and the squares.

### 3. Rayleigh estimates on a short step

Put \(\mathcal B=H-E_0\) for the rotor and
\(\mathcal B=I-T/\lambda_0\) for Wilson time.
The corresponding free values on a size-j product
are \(b_j=4j\kappa\) and \(b_j=1-e^{-4j\kappa}\).
For bounded \(\kappa\) we need accuracy in
**units of \(\kappa\)** as the time step shrinks.
The following estimates are uniform.
\[
 \begin{split}
 \|(\mathcal B-b_j)v_S\|_2&\le C_d\kappa|\xi|,\\
 |\langle v_S,(\mathcal B-b_j)v_S\rangle|
                         &\le C_d\kappa|\xi|^2 .
 \end{split}                                                    \tag{10}
\]
Let \(f_S=\chi_S e^{-2g_S}\). By (5)–(6) its
\([2]\) norm is bounded in a fixed small complex
disk of \(\xi\). It equals \(\chi_S\) at zero.
In the following calculation use the **full** ratio
algebra, including the constant output.

For the rotor, division by the ground state gives
\(\psi^{-1}\mathcal B\psi=K-\Gamma(g,\cdot)\).
The per-link estimates of K1 bound the drift from
the graph norm \(\|Kf\|_{\cal A}\) by a constant
times \(|\xi|\). The same product estimate before
any constant projection includes the constant
output. For Wilson write
\(U=\psi^{-1}(T/\lambda_0)\psi\). K3b's conjugation
gives the one-period solution of
\[
        y'=-K y+C(\tau) K y,\qquad y(0)=f,\quad y(1)=Uf.
\]
The kick cancels. The notation \(C(\tau)K\)
means the derivative of the nonlinear log term,
annihilating constants, with a sign consistent with
the evolution. K3a (9) and K3b (9), taken before
the constant projection, give
\(\sup_\tau\|C(\tau)\|_{{\cal A}\to{\cal A}}\le
C|\xi|=\delta<1\) on a fixed complex disk. Those
estimates are coefficientwise and include infinite
Fourier sums. The Duhamel formula implies
\[
 \begin{split}
 \int_0^1\|K y(\tau)\|_{\cal A}\,d\tau
       &\le \frac{\|(I-D)f\|_{\cal A}}{1-\delta},\\
 \|(U-D)f\|_{\cal A}
       &\le\frac{\delta}{1-\delta}\|(I-D)f\|_{\cal A}.
 \end{split}                                                    \tag{11}
\]
Indeed the free integral of the sum of block norms
uses exactly \(\int_0^1 k_\alpha e^{-\tau k_\alpha}d\tau\).
On the inhomogeneous part, integration in future
time from its starting phase gives at most one per
block. Take the sum of norms and absorb the factor
\(\delta\). The series solving the integral equation
for Ky converges in this integrated norm and gives
analytic dependence, or use K3b at fixed volume
and the same uniform estimate. Notice that
\(\|(I-D)f\|_{\cal A}\le\|Kf\|_{\cal A}\).

Thus in either case the analytic residual
\(r_S=(\psi^{-1}\mathcal B\psi-b_j)f_S\) in the
ratio formula is bounded by \(C_d\kappa\) on
a fixed disk and zero at the origin. In the complex
disk use the log conjugation without normalizing
a complex vector. The actual positive normalization
is needed only on the real segment. Cauchy's estimate
bounds the residual by \(C_d\kappa|\xi|\) and its
remainder after the linear part by
\(C_d\kappa|\xi|^2\). Multiplying by the real unit
vacuum proves the first line in (10).

Every term of the first-order residual changes a
fundamental label on at least one link of S to zero
or two. The derivative of \(f_S\) multiplies by a
square touching S, while the first drift uses a
square on an active input link. Free evolution,
including the two free intervals around a single
drift insertion in (11), preserves all labels.
The test against \(v_S\) has measure and factor
\[
       \psi^2 f_S={\cal Z}^{-1}\chi_S e^{2(g-g_S)} .
\]
The exponential is independent of S. Conditional
Haar orthogonality kills the linear residual exactly.
The integral of the remaining bounded error costs
at most a fixed factor, proving (10).

It follows for the orthonormal columns in (9) that
\[
        \langle o_S,\mathcal B o_S\rangle
                        = b_j+O_d(\kappa|\xi|^2).               \tag{12}
\]
Indeed for fixed j the diagonal entry of
\(V^*(\mathcal B-b_j)V\) at S is as in (10).
Every entry in its S column and row is
\(O_d(\kappa|\xi|)\), and every entry of the
whole matrix is \(O_d(\kappa)\) by (10) applied
at the respective sizes. Expand (9) around the
S coordinate on both sides. The column sums of
the deviations are \(O_d(|\xi|)\). No factor
counting the total number of columns enters (12).
For Wilson \(\kappa\le1\), (12) gives a lower bound
\(e^{-4j\kappa}(1-C_d\kappa|\xi|^2)\) on the normalized
transfer Rayleigh quotient.

### 4. A multiplicative comparison for large Wilson \(\kappa\)

If \(\kappa\) grows, (12) alone would be inadequate for
an exponentially small free transfer eigenvalue. There
is a useful test from the other side of the Gram
product. Write
\[
 X=\sqrt D h/\sqrt{\lambda_0},\qquad f=X\psi,\qquad
      \sqrt D f=\sqrt{\lambda_0}\,\psi/h .
\]
Let \(\mathbb E_S\) be Haar averaging over the links
of S and put \(w_S=\chi_S\mathbb E_S f\).
These are physical vectors of norm at most one,
since \(\chi_S\) has conditional Haar squared norm
one and f is a unit vector. The S links in this
test vector have precisely the fundamental labels.
Averaging commutes with the free convolution.
Consequently for \(|S|=j\) and any column R,
\[
 e^{2j\kappa}\langle w_S,X v_R\rangle
 =\int \psi^2\chi_S\chi_R e^{-2g_R}
              \frac{\mathbb E_S(\psi/h)}{\psi/h}.               \tag{13}
\]
Indeed moving \(\sqrt D\) onto \(w_S\) produces the
factor \(e^{-2j\kappa}\), times
\(\chi_S\mathbb E_S(\sqrt D f)\). In particular the
estimate has no inverse norm from a small electric
eigenvalue.

Write \(g^-=g-sM/2\). The final quotient in (13) is
\((\mathbb E_S e^{g^-_S})e^{-g^-_S}\), where the
subscript denotes the same touching-block restriction.
It is \(1-\xi(g^-_1)_S+O_d(|\xi|^2)\) in supremum
norm by (6) and Haar averaging, uniformly in t.
For R=S the outside measure after removing \(2g_S\)
is independent of the S links. The linear term therefore
vanishes by the same evenness of \(\chi_S^2\) as in (8).
The denominator comparison there gives \(1+O_d(|\xi|^2)\)
for (13). If \(R\ne S\), remove all remaining exponential
terms touching \(S\cup R\) at cost \(O_d(|\xi|)\)
uniformly relative to the outside weight. Haar
orthogonality gives zero for the leading term.
Now (9) on the **input** columns shows
\[
       e^{2j\kappa}\langle w_S,Xo_S\rangle
                            =1+O_d(|\xi|^2).
\]
Cauchy–Schwarz and \(X^*X=T/\lambda_0\) give
\[
       \langle o_S,T o_S\rangle/\lambda_0
                   \ge e^{-4j\kappa}(1-C_d|\xi|^2).            \tag{14}
\]
For \(\kappa\ge1\) this suffices as \(p\le q\).
For smaller \(\kappa\) use (12), retaining its
factor \(\kappa\).

### 5. Optimal weight and a trace-norm approximation

For the exact trial family or any subfamily let
\(\mathcal P\) denote its orthogonal projection.
For either \(\tau=p\) or \(p/2\), on each
orthonormal column with \(|S|=j\) we have
\[
          \langle o_S,A_\tau o_S\rangle
                    \ge e^{-4j\kappa\tau}(1-o_d(1)).           \tag{15}
\]
The same is true if the generator H or the one-step
T is first compressed to \(\mathcal P\), with the
**original** normalization. Indeed use scalar Jensen
for the spectral measure and the convex exponential
or the power \(x^\tau,\ \tau\ge1\) in the Wilson case.
The uncompressed and compressed first Rayleigh
quotients coincide. The total exponent error is
\(O_d(q|\xi|^2)=o(1)\) by (1), using (12) and (14).
The bound is uniform in the choice of S.

The number of size-l sets is \(N^l/l!+O_l(N^{l-1})\)
as in K5. Summing (15) at p gives the lower bound
in (3). The upper is K5's best-rank law and min–max
for the compressed eigenvalues. This proves (3)
even if the fraction b of size-j sets was chosen
arbitrarily. It does not assume exact eigenvectors
inside any particular window.

With all sizes through d define
\(C_d=\sum_S e^{-4q|S|}|o_S\rangle\langle o_S|\),
where this symbol now denotes an operator. Equation
(15) at \(p/2\) gives, using the uncompressed A,
\[
 \begin{aligned}
 \|A_p^{1/2}-C_d^{1/2}\|_{\rm HS}^2
 &=\operatorname{Tr} A_p+\operatorname{Tr} C_d
       -2\sum_S e^{-2q|S|}\langle o_S,A_{p/2}o_S\rangle\\
 &\le e^\lambda-\sum_{l=0}^d\lambda^l/l!+o_d(1).
 \end{aligned}                                                  \tag{16}
\]
Only the total trace limit in K5 is needed for this
step. The trace norm of the difference of the two
squares is bounded by the Hilbert–Schmidt norm
in (16) times the sum of the Hilbert–Schmidt norms
of the square roots, by factoring in two terms and
using Hölder. By (9),
\(\|v_S-o_S\|_2=O_d(|\xi|)\) uniformly. Replacing
the rank-one terms accordingly costs
\(O_d(|\xi|)\sum_S e^{-4q|S|}=o_d(1)\) in trace norm,
giving (4). The order of limits in (4) is essential
to this proof.

For the gap, K5 (6) and K4b's first ordered lower
give
\[
                \Delta_1\ge 4\kappa(1-C|\xi|^2) .
\]
Indeed a single elementary square is good, two
or more good squares cost more, and a physical
label with no good square has degree at least six
on even \(L\ge6\). Its comparison cost is at least
\(6\kappa(1-D)>4\kappa\). Labels containing both
types only increase the lower. In the exact trial
span the vacuum column is exact and orthogonal to
the others. One singleton and the vacuum give a
two-dimensional min–max upper using (12) or (14).
Consequently the uncompressed and compressed gaps
both lie in
\[
          4\kappa+O(\kappa|\xi|^2)
\]
for any fixed family size bound d including at
least one such singleton and the vacuum. For Wilson
with \(\kappa\ge1\) the upper error from (14) is
even \(O(|\xi|^2)\). Multiplication by p proves
the stated gap comparison.

### 6. Replacing the vacuum by finite tensors

Here is a finite version with a deliberately generous
order margin. At \(\xi=0\) use the free columns directly.
For nonzero \(\xi\) small take
\[
 n=\max\left(2,\left\lceil
       \frac{(4d+32)\log N}{\log(1/|\xi|)}
                             \right\rceil\right).
\]
Keep the ground-log coefficients through order n
from the K1 or K3b recursion. No full transfer
eigenfunction is required for these coefficients.
For each S reverse the signs of the blocks touching
S as in (2). Assign each nonconstant retained
block to its first active link in a fixed ordering.
Call the resulting sums \(L_e(S)\), each independent
of links outside a radius \(O(n)\) about e by §1.
All these sums have \([2]\) norm at most
\(C|\xi|\), and there are N of them.

Let \(p_n(x)=\sum_{l=0}^n x^l/l!\), put
\[
       v_S^\circ={\cal Z}^{-1/2}\chi_S\prod_e p_n(L_e(S)),
       \qquad \widetilde v_S=P_n v_S^\circ ,
\]
where \(P_n\) now denotes the product projection
retaining twice-spin through n per link. In constructing
the span omit the unknown common scalar. For comparison
use it on every column.

**Relative log and polynomial errors.** The omitted log
tail in the \([2]\) norm is bounded by
\(CN(C|\xi|)^n\) by summing (6) over links, using
degree at most \(4l\) at order l and slightly reducing
the radius to absorb the quadratic weight. In the same
algebra
\[
     \|e^{-L_e}p_n(L_e)-1\|_{[2]}
                        \le (C|\xi|)^{n+1}
\]
after increasing C. Multiply the relative factors, also
including the exponential of the missing log. This
costs at most \(\exp(CN(C|\xi|)^n)-1\) for their
deviation from one. In particular
\[
 \|(v_S^\circ-v_S)/\psi\|_{[2]}
               \le C_d N(C|\xi|)^n .                           \tag{17}
\]
The estimate avoids a product of extensive absolute
Fourier norms. In Hilbert norm the error has the same
upper bound, and applying \(\mathcal B\) to it costs
at most an additional factor \(C\kappa\) by (5),
the rotor drift bound or (11).

**Link projection.** To bound one link directly in (2)
split the signed logarithm \(g-2g_S\) into terms
touching that link and terms independent of it. For
the touching part, weight each block norm also by
\(z^{\alpha_e}\), with \(z=v/|\xi|>1\) from (6).
This weighted norm is submultiplicative. At order l
a single link has label at most l by the ancestral
description. Thus the touching part has weighted
norm at most C. Its exponential costs at most \(e^C\).
The factor \(\chi_S\) has weighted norm at most
\(4^d z\), since the link lies on at most one of its
squares. The tail beyond n is therefore bounded in
supremum by \(C_d z^{-n}\) for this product. The
independent exponential, divided by \(\sqrt{\cal Z}\),
has \(L^2\) norm at most \(e^{O_d(|\xi|)}\) by
comparison with \(\psi\). It commutes with the
one-link projection. The union bound over links in
squared norm, followed by (17), proves
\[
  \|\widetilde v_S-v_S\|_2+\|(I-P_n)v_S^\circ\|_2
          \le \epsilon_N=C_d N(C|\xi|)^n
          =O_d(N^{-2d-15}).                                    \tag{18}
\]
For the last inequality take L large enough that
\(C|\xi|\le|\xi|^{1/2}\).

**Stability of the form estimates.** There are
\(R=O_d(N^d)\) columns. By (18) the induced column
norm change in G is \(O_d(R\epsilon_N)\). The same
holds for the inverse square root by its convergent
series near I. The new orthonormal vectors are
therefore within \(O_d(R\epsilon_N)\) of the old
vectors. Before projecting them, use those **same
new coefficients** on the columns \(v_S^\circ\)
and call any resulting vector x. Then
\[
 \|x-o_S\|_2=O_d(R\epsilon_N),\quad
 \|\mathcal B(x-o_S)\|_2=O_d(\kappa R\epsilon_N),\quad
 \|(1-P_n)x\|_2=O_d(\epsilon_N)
\]
by (10), (17)–(18) and the column bounds on the
coefficients. To handle the last projection observe
that
\[
                        \|[\mathcal B,P_n]\|\le C\kappa N.
\]
For the rotor only the bounded potential enters.
For Wilson, if \(\kappa N\le1\), use
\(|s|\le C\kappa|\xi|\), \(\|M\|_\infty\le N\) and
\(1\le\lambda_0\le e^{|s|N}\) to get
\(\|T/\lambda_0-D\|\le C\kappa N\). If \(\kappa N>1\)
the contraction bound suffices. D commutes with \(P_n\).

The change of a form entry on projecting two such
vectors x,y is at most
\[
 \|(1-P_n)x\|\,\|\mathcal B y\|
       +\|x\|\,\|[\mathcal B,P_n]\|\,\|(1-P_n)y\|.
\]
This follows by expanding the two omitted pieces,
using \(P_n\mathcal B(1-P_n)=[P_n,\mathcal B](1-P_n)\).
All vectors are in the operator domain at fixed
volume. Thus the total change from the original
orthonormal form entries is \(O_d(\kappa(R+N)\epsilon_N)\).
For the rotor and bounded \(\kappa\) the exponent
cost after multiplication by p is \(o(1)\), since
\(p\kappa=q=O(\log N)\). For \(\kappa\ge1\) in Wilson
time, \(p\ge2\) implies \(e^{-4j\kappa}\ge
e^{-2jq}\ge c_d N^{-j/2}\) for fixed j. Even after
division by this small free weight the exponent
cost is \(o(1)\). Equations (3)–(4) therefore hold
with the projected columns. For the gap use the
same form estimates on the two-by-two test with
the vacuum and a singleton, including the off-diagonal
entry. Min–max and the vacuum test bound the displacement
of the normalizing level as well. This proves the
\(o(1/p)\) gap comparison for the finite recipe.

**Finite matrix elements.** The trial functions before
projection are products of finite Fourier polynomials.
Projection onto all spins through n is a product of
finite character kernels. Their contractions and the
Gram matrix are Haar integrals of such polynomials.
For the rotor the kinetic matrix is diagonal in the
link labels and the magnetic insertion is polynomial.
For Wilson, to avoid an exact spatial exponential
replace h by \(\widetilde h=\prod_P p_n(sX(U_P)/2)\).
The ratio to h differs from one in supremum by at
most \(C N(C|s|)^{n+1}\) by the same multiplicative
argument. Consequently
\(\|\widetilde h D\widetilde h-T\|/\lambda_0\)
is at most a fixed multiple of this bound, by left
and right multiplication of T by the ratio. It
is \(O(\kappa N(C|\xi|)^n)\) since
\(|s|\le C\min(1,\kappa)|\xi|\). For a compressed
matrix of rank R the absolute error in its p trace,
divided by \(\lambda_0^p\), is at most
\(R p\,\eta(1+\eta)^{p-1}\) by eigenvalue comparison
and the mean value theorem, where \(\eta\) is the
relative operator norm error. This tends to zero by
the chosen n and \(p\kappa=O(\log N)\). For the
covered small rates the preceding eigenvalue comparison
also absorbs this norm error. The signed replacement, even without pointwise
positivity, is a positive semidefinite sandwich.
Only electric labels through \(5n\) can occur between
its two polynomial factors, since at most four faces
touch a given link. Hence an exact finite contraction
with the indicated scalar coefficients suffices at
the level of this recipe. In particular no numerical
rounding or error guarantee for a further approximate
contraction is being assumed.

## Not done / not checked

K1 at `101f71bf`, K3a at `92d59987`, K3b at `4ea6a8a2`, K4a at `a461b895`,
K4b at `799e8240` and K5 at `2609cd03` are inputs. The projection
in §6 acts on the symmetric Wilson transfer basis, unlike
the electric-basis compression of K4e. The two estimates
should not be substituted for one another. Sol reviewed
the cancellation, ratio residuals, orthogonalization,
large-κ test and thermal comparison on paper.
The full source and the finite recipe await independent
cross-family review. This is a paper calculation.

An ideal column in (2) depends on the vacuum. The finite
recipe solves that dependence in the sense of finite
algebraic operations and scalar coefficients at each
fixed order. Its multipliers can cover many links. A
bound on the final spin per link gives no comparable
bound on internal contraction dimensions or the size
of a dense orthogonalization. The trace estimate in
(4) first fixes d and then sends it to infinity. The
proof gives neither a practical error controller at
a named simulation point nor spatial continuum control.
The smallness in (1) excludes fixed nonzero magnetic
product \(st\) in the large-t crossover and excludes
isotropic weak coupling.

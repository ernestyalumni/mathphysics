# YM-R515. Physical multiplication insertions in the electric-symmetric tensor convention

The transfer convention matters for applying the spin
buffer in R513 to Wilson observables. In the
spatially symmetric physical transfer \(T=V^{1/2}DV^{1/2}\),
an equal-time spatial mark is ordinary multiplication.
A spin tensor for the electric-symmetric transfer
\(A=D^{1/2}VD^{1/2}\) can represent the same readings
using an explicitly marked step.

## 1. Exact transfer and marked-step identities

At a fixed finite spatial regulator let \(D\) be the
positive electric factor on the physical gauge space,
\(V\) the strictly positive bounded spatial multiplication,
and \(S=D^{1/2}V^{1/2}\). Then \(A=SS^*\), \(T=S^*S\).
For the positive Wilson electric factor at finite positive
temporal coupling, \(D\) is injective and has dense
range. Thus \(S=U T^{1/2}=A^{1/2}U\) has unitary
polar part \(U\) on the physical space. A general
non-injective case can be expressed on the corresponding
support spaces, with positive pads killing the null
components.

For bounded spatial multiplication \(M\), define
\[
      \widehat M=S M S^*
                   =D^{1/2}V M D^{1/2}.                \tag{1}
\]
The latter equality uses commutation of the two
multiplications. Then for \(u,v\ge1/2\),
\[
 U T^u M T^v U^*
              = A^{u-1/2}\widehat M A^{v-1/2}.          \tag{2}
\]
This identity only uses positive bounded powers.
It avoids evaluating an inverse on small electric
eigenvalues. The operator on the right is the
actual physical insertion under the unitary
identification. Bare multiplication by \(M\) in
the \(A\)-representation generally has different
matrix elements.

For a product of \(s\) insertions, the two endpoint
gaps each lose \(1/2\), each interior gap loses one,
and each mark becomes (1), assuming all remaining
exponents are nonnegative. Taking half-integer
endpoint gaps and integral interior gaps gives an
integer-power word in \(A\). The underlying reflected
two-point traces then use the corresponding integer
physical separations. Zero remaining gaps need no
new projection between consecutive factors.
The cyclic version of the identity is
\[
 \operatorname{Tr}\!\left(\prod_{j=1}^s T^{r_j}M_j\right)
  =\operatorname{Tr}\!\left(\prod_{j=1}^s
                              A^{r_j-1}\widehat M_j\right),
                  \qquad r_j\in\mathbb N,\ r_j\ge1.    \tag{3}
\]
For example writing \(A^{r-1}\widehat M=S T^{r-1}M S^*\)
makes the cyclic cancellation explicit. Both versions
have the native partition denominator, since
\(\operatorname{Tr}A^N=\operatorname{Tr}T^N\).
If a native word uses other placements, identify
its insertions before applying (2) or (3).

## 2. Polynomial magnetic factor and error

Suppose \(V_d\) is a positive magnetic polynomial
multiplication with pointwise
\(0\le V-V_d\le\zeta V\). Set
\(A_d=D^{1/2}V_dD^{1/2}\) and
\(\widehat M_d=D^{1/2}V_d M D^{1/2}\).
The relative transfer estimate
\((1-\zeta)A\le A_d\le A\) follows at once.
Both marked matrices have operator norms at most
\(\|M\|\|A\|\). Moreover
\[
                     \|\widehat M-\widehat M_d\|
                             \le\zeta\|M\|\|A\|.        \tag{4}
\]
Indeed one can write the difference as
\(S [(1-V_d/V)M]S^*\) with the multiplier
bounded by \(\zeta\|M\|\). A complex bounded
multiplication mark obeys the same operator norm inequality.
For a real mark its signed quadratic bounds also hold.

If the spatial mark is finite character degree, the
factor \(\widehat M_d\) is banded with spin width
bounded by the sum of the \(V_d\) width and the
mark degree per link. The compressed computations
use \(P_J\widehat M_d P_J\). Every marked step has
duration one in the product norm and width budget.
Therefore R513 applies to short left and right words
containing these marked steps, with the same common
partition normalization. To replace the magnetic factor
in a whole short product, each marked step has relative
norm budget (4) and each unmarked step has the
corresponding \(\zeta\|A\|\). The middle long power
uses the positive-order trace comparison of R513.

The two positive transfer layouts in the open square
controls are already described in R79. Equations
(1)–(4) give the insertion and budget needed to use
the electric-symmetric spin margins for the physical
spatial observable. The result supplies no new
four-dimensional transfer evaluation, matched native
word set or empty physical shell.

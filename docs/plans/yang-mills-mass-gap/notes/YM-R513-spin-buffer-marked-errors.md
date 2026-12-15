# YM-R513. A spin buffer for short padded tensor marks

The error exponent of R512 can be small when one marked
gap is short. For a finitely banded transfer in spin labels
and a prescribed bounded marked word, a larger exterior
spin cutoff preserves the short segments exactly on a
smaller interior spin space. The remaining errors are
Schatten two errors at one long segment. This is a
finite-regulator tensor certificate.

## 1. Positive transfer and two cutoffs

Let \(A\ge0\) be bounded, and let
\(P_j\) be increasing orthogonal projections indexed by
coordinatewise spin cutoffs. Suppose \(A\) is banded
with nonnegative component widths \(d_A\), so
\(A\operatorname{ran}P_j\subset\operatorname{ran}P_{j+d_A}\)
for all \(j\). Let bounded insertions \(O_i\) and their
adjoints satisfy the same inclusion with widths \(d_i\).
Uniform one-number cutoffs are a special case.
Put \(B_J=P_J A P_J\) and extend by zero.
Suppose
\[
                  L A^v R
\]
is the marked operator before normalization, where
\(v\ge1\) is a long transfer segment. The factors \(L,R\)
are finite products of short transfer powers of total
duration \(u\) and bounded insertions. Let \(d_L,d_R\)
be the sums of their bandwidths including the powers,
and let \(C_O\) be the product of operator norms of
all the insertions. Assume
\[
       J\ge j_0+\max(d_L,d_R)                           \tag{1}
\]
coordinatewise. Define \(\widetilde L,\widetilde R\) by
using \(B_J\) and the compressed insertions. Remove
unneeded leading or trailing identity factors. Then
\[
     (L-\widetilde L)P_{j_0}=0,\qquad
     P_{j_0}(R-\widetilde R)=0 .
\]
In the first identity apply factors in their actual
right-to-left order and track the accumulated margins.
For the second identity apply the same argument to
the adjoint word. Neither identity requires
commutation of the bounded insertions with \(A\).

For the long segment put
\(\Delta_{2v}(j)=\operatorname{Tr} A^{2v}
-\operatorname{Tr} B_j^{2v}\), with the true heat
trace finite. By scalar Jensen on the compressed
eigenbasis,
\[
 \|(I-P_j)A^v\|_2^2
   =\operatorname{Tr} A^{2v}(I-P_j)
     \le\Delta_{2v}(j).
\]
The same is true for \(A^v(I-P_j)\) by adjunction.
R512 at \(p=2\) also gives
\(\|A^v-B_J^v\|_2\le\sqrt{\Delta_{2v}(J)}\).
Telescope the short segments and the middle factor.
Each short-word difference is bounded in norm by
twice its product bound and lands outside the smaller
projection on the long segment's side. It follows that
\[
 \|L A^v R-\widetilde L B_J^v\widetilde R\|_2
 \le \|A\|^u C_O
       \left[4\sqrt{\Delta_{2v}(j_0)}
                          +\sqrt{\Delta_{2v}(J)}\right].\tag{2}
\]
Different outside segments can use their own interior
projection and loss if those are certified separately.

For a paired ambient trace at \(N=2(u+v)\), divide
(2) by \(\sqrt{\operatorname{Tr} A^N}\).
The explicit penalty is
\(\|A\|^u(\operatorname{Tr} A^{2v}/\operatorname{Tr} A^N)^{1/2}\)
times the square roots of the relative losses at \(2v\).
This method trades a bandwidth margin and a slightly
shorter trace certificate for the half-power error
even at the short marked pad. An approximation that
uses its own trace normalization additionally needs
the relative trace comparison at \(N\).

## 2. An approximate banded factor

Suppose the original transfer is \(A\) and a banded
positive factor \(A_d\) is known to satisfy
\((1-\zeta)A\le A_d\le A\), \(0\le\zeta<1\).
This hypothesis follows, for example, from a verified
pointwise relative polynomial approximation of magnetic
multiplication in \(A=\sqrt D V\sqrt D\).
It need not hold for a bare character coefficient cut.
Let \(L_d,R_d\) use the new factor, with the same bounded
insertions. Then \(\|A-A_d\|\le\zeta\|A\|\), so a
telescoping replacement of all \(u\) short transfer
steps costs at most
\(u\zeta\,\|A\|^u C_O\|A^v\|_2\).
For integer \(v\ge1\), interlacing under the positive
order and the trace comparison give
\(\operatorname{Tr} A_d^{2v}
\ge(1-\zeta)^{2v}\operatorname{Tr} A^{2v}\).
R512 therefore bounds the difference between the
two long powers by
\(\sqrt{1-(1-\zeta)^{2v}}\|A^v\|_2\).
Adding the two estimates gives
\[
 \|L A^v R-L_d A_d^v R_d\|_2
 \le \|A\|^u C_O\,\sqrt{\operatorname{Tr}A^{2v}}\,
        \big[u\zeta+\sqrt{1-(1-\zeta)^{2v}}\big].       \tag{3}
\]
Equation (2) can now be applied to \(A_d\) using its
own trace differences and a separately verified
common normalization. If only upper bounds on total
trace losses versus \(A\) are available, then
\(\operatorname{Tr} A_d^{2v}-\operatorname{Tr}
(P_j A_d P_j)^{2v}\) is no larger than the corresponding
total loss.

## 3. Application to character tensor networks

For the physical SU(2) spin-network basis, multiplication
by a fixed matrix coefficient of twice-spin \(r\) changes
a link label \(j\) by at most \(r\). This follows from
the Clebsch–Gordan range \(V_j\otimes V_r\).
A polynomial gauge-invariant mark has an adequate
coordinate bandwidth by adding the largest label
occurrence at each link. The Gauss projection
preserves the link labels, so gauge-invariant
compression obeys the same selection rule.
For the positive electric diagonal and finite magnetic
polynomial in \(A_d=\sqrt D V_d\sqrt D\), the electric
factors do not enlarge any cutoff, and the magnetic
bandwidth comes from the character factors of \(V_d\).
A spatially local mark needs a margin only on the
link coordinates it touches, in addition to the
margins of the short transfer products.

This is an error budget for the same-period marked
vector and a positive tensor filter such as R474 or
R500b. It requires verified trace losses, a matched
spectral transfer and bounded physical-slice insertions.
It gives no bound on the cost of contracting the
resulting tensors or on an actual four-dimensional
physical shell.

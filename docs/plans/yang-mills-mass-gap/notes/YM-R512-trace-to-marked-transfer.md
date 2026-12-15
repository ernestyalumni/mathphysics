# YM-R512. Same-period trace loss controls marked tensor errors

R474 and R500b require errors on physical transfer and
marked vectors. A finite spin truncation often gives
a certified loss in the partition trace at a specified
period. Under positive order or exact orthogonal
compression, that trace certificate also controls concrete
Schatten errors for the same-period marked contractions.
The duration of the shortest retained unmarked segment
sets a necessary exponent in this reduction.

## 1. Transfer powers from the paired partition trace

Let \(A\ge0\) be the actual positive transfer and
\(B\ge0\) its approximation on the same space.
Assume either \(0\le B\le A\) or \(B=PAP\) with an
orthogonal projection \(P\), extended by zero. Let
\(Z=\operatorname{Tr} A^N<\infty\), \(N\ge2\), and
let
\[
    \eta=1-\operatorname{Tr} B^N/Z,\qquad 0\le\eta<1 .
\]
The order or the variational compression ensure
\(\operatorname{Tr} B^N\le Z\). For \(1\le m\le N/2\),
put \(p=N/m\). Then
\[
 \|A^m-B^m\|_p
                   \le 2^{1-1/p}(\eta Z)^{1/p}.         \tag{1}
\]
For \(p=2\) the improved bound is
\(\|A^m-B^m\|_2^2\le\eta Z\).

To prove this, let \(X=A^m,Y=B^m\). If \(u\) is a
unit eigenvector of \(B\) with eigenvalue \(\lambda>0\),
\(\langle u,Au\rangle\ge\lambda\) by order, or equality
holds for the compression. The scalar spectral Jensen
inequality with \(m\ge1\) implies
\(\langle u,Xu\rangle\ge \lambda^m\).
In particular
\(\operatorname{Tr}(Y^{p-1}X)\ge\operatorname{Tr}Y^p\).
The same inequality with \(p=2\) yields
\[
 \operatorname{Tr}(X-Y)^2
  =\operatorname{Tr}X^2+\operatorname{Tr}Y^2-2\operatorname{Tr}(XY)
  \le \operatorname{Tr}X^2-\operatorname{Tr}Y^2 .
\]
For arbitrary \(p\ge2\), if \(Y\ne0\) use
\(Y^{p-1}/\|Y\|_p^{p-1}\) as a norming functional.
The midpoint has norm at least \(\|Y\|_p\) by the
preceding trace pairing. The Clarkson–McCarthy
inequality in Schatten \(p\) gives
\[
 \left\|\frac{X+Y}{2}\right\|_p^p+
 \left\|\frac{X-Y}{2}\right\|_p^p
             \le \frac{\|X\|_p^p+\|Y\|_p^p}{2}.
\]
This implies (1), also when \(Y=0\).
See [Bourin and Lee, §2](https://arxiv.org/abs/2004.09993)
for the Clarkson–McCarthy inequality. This proof uses a
scalar Jensen inequality on a \(B\)-eigenbasis rather
than an order assertion about positive integer powers.
The trace pairings are finite by Schatten Hölder when
the transfers have infinite rank.

For the R474 positive instrument using a step \(m\),
normalize the actual and approximate transfer powers
by their own top values. If \(s=\|A^m\|>0\) and \(B\ne0\),
then
\[
 \left\|\frac{A^m}{\|A^m\|}-\frac{B^m}{\|B^m\|}\right\|
 \le 2\|A^m-B^m\|/s
 \le 2^{2-m/N}\eta^{m/N}
          \left(\frac{Z}{\|A\|^N}\right)^{m/N}.          \tag{2}
\]
The vacuum-normalized heat weight in parentheses is an
explicit factor. It can be bounded using the same
trace bracket and a certified vacuum lower value.

## 2. Same-period marked words

Let the marked half word consist of positive powers
\(A^{m_j}\) separated by bounded insertions \(O_j\),
where the sum of all positive gaps is \(N/2\).
Include padding at its two boundaries as needed.
Write \(V_A\) and \(V_B\) for the corresponding products
with all powers taken from \(A\) and \(B\). The bounded
insertions are the same operators in both products.
If \(B=PAP\), insertions between positive powers can
equivalently be compressed by \(P\) without changing
\(V_B\). Combine insertions at zero time separation into
one operator before compressing if the intended exact
word has no intermediate projection.

Let \(C_O=\prod_j\|O_j\|\). Take
\(p_j=N/m_j\ge2\). The reciprocals sum to \(1/2\).
Schatten Hölder gives
\(\|V_A\|_2\le C_O\sqrt Z\) and
\(\|V_B\|_2\le C_O\sqrt{\operatorname{Tr}B^N}\).
Telescoping the factor changes and applying (1) and
Hölder in the same exponents gives
\[
  Z^{-1/2}\|V_A-V_B\|_2
        \le C_O\sum_j2^{1-m_j/N}\eta^{m_j/N}.            \tag{3}
\]
Every power on the right uses the trace error at the
**same** period \(N\). No bound at a shorter period is
used. If the approximate word is normalized by
\(\operatorname{Tr}B^N\) rather than \(Z\), add
\(C_O(1-\sqrt{1-\eta})\) to (3). For an approximate
bounded insertion, its operator-norm error times the
product of the other insertion bounds is an additional
term by the same telescope. This does not require the
insertions to commute with the transfer.

The scope here is a word with bounded physical-slice
operators and matched transfer powers, or an
equivalent explicit product with certified insertion
errors. For a mark given only by a general integral
kernel, its factorization and preservation under
the compression need verification. The trace loss
also needs to be a certificate on the actual
compatible transfer or positive order approximation.
A trace value for a finite tensor computed without
a relative loss bound cannot be used as \(\eta\).
Equations (2) and (3) may be inserted as the two
distinct error inputs of a positive shell instrument.

## 3. The short padded segment matters

For \(A=\operatorname{diag}(1,\alpha)\),
\(0<\alpha<1\), and \(P=\operatorname{diag}(1,0)\),
the loss is \(\eta=\alpha^N/(1+\alpha^N)\).
The operator error of one step \(m\) is
\(\alpha^m=(\eta/(1-\eta))^{m/N}\).
The exponent in (2) cannot be uniformly increased
using only the paired trace loss. For a word
\(A^u O A^v\) with \(u+v=N/2\), \(u,v>0\), and
\(O\) mapping the vacuum to the discarded mode, the
approximate word is zero and the normalized omitted
amplitude is \(\alpha^u/\sqrt{1+\alpha^N}\).
It exhibits the same limitation in (3) for a short
left pad. This distinction remains even for a rank
one exact tensor compression and a single bounded mark.
The inequalities leave the actual four-dimensional
trace-loss certificate, matched observable inputs and
continuum band comparison as separate requirements.

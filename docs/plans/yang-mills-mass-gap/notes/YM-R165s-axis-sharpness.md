# YM-R165s | Sharpness of the comparison from separate axis moments

## Result

Fix any integers \(1\le m<n\). With only permutation symmetry and the existence of positive power sums separately in every axis, the multiplier \((2n/m-1)^3\) of YM-R165 is optimal for matching time and spatial enlargement. This is true for **each** \(m\), including arbitrarily large \(m\). The best uniform constant in the density inequality is eight. Even a strictly positive local spin kernel requires the latter constant when \(m=1\) is allowed.

## Labels

**conjectured**. Analytic control. A parallel Codex investigation supplied the construction. No numerical test, formal replay or claim of sharpness for the ordinary Wilson measure.

## Evidence

### 1. Integer multiplicities on the entire domain

For \(x=(x_1,\ldots,x_4)\) of positive integers let
\[
 Z_A(x)=2^{-\prod_j(x_j-m)}
    \prod_{i\ne j}\prod_{s=1}^{m-1}
       \left(1+2^{-A x_i(x_j-s)}\right)^{m^4 x_k x_\ell},             \tag{1}
\]
where the pair \(i,j\) is ordered, \(k,\ell\) are the complementary indices, and \(A\) is a positive integer. Symmetry is exact. Show that for each choice of three fixed lengths this is a sum \(\sum_\nu \lambda_\nu^t\) of finitely many positive powers, counted with **integer** multiplicities independent of \(t=x_h\). This supplies a constant approximating sequence in AxisMoments for \(\log Z_A\).

Each correction factor in (1) is such a sum. If \(h=i\), apply the binomial theorem. If \(h=j\), the term of index \(p\) in that expansion comes with the additional integer multiplier \(2^{A x_i s p}\). If \(h=k\) or \(\ell\), the factor is a single power. Products of sums are sums of powers with multiplicities multiplied.

The leading factor has base \(2^{-P}\) and coefficient \(2^{mP}\), where \(P=\prod_{j\ne h}(x_j-m)\). If \(P<0\), select a transverse \(j\) with \(s=x_j<m\). The specific correction factor with indices \((h,j,s)\) is identically \(2^{m^4 x_k x_\ell}\). Use this one factor first to clear the denominator of \(2^{mP}\), since
\[
         m|P|\le m^4 x_k x_\ell
\]
by \(m-x_j\le m\) and \(|x_i-m|\le m x_i\) for all positive lengths. This argument covers periods below \(m\). Omitting the corrections would leave fractional multiplicities there. For \(m=1\) they are unnecessary.

If desired all power bases can be made at most one without changing the costs. Divide by \(2^{B\prod_i x_i}\) where \(B=(m+1)^4+12(m-1)m^4(1+A m)\). The result is at most one using \(\log_2(1+2^u)\le1+\max(u,0)\). Along each axis this rescales every base by the same positive factor. A base above one would contradict the bound at long time.

### 2. Cost ratios

For positive integers \(h,u,c,d\) set
\(K_A(h;u,c,d)=2\log Z_A(h,u,c,d)-\log Z_A(2h,u,c,d)\).
At fixed periods all at least \(m\) the correction product tends to one as \(A\to\infty\). The leading exponent contributes \(-2(h-m)+(2h-m)=m\) times the transverse product, so
\[
        K_A(h;u,c,d)\longrightarrow m(u-m)(c-m)(d-m)\log2.
\]
In particular, at \(h=m\) and any \(c,d\ge 2m\), the cost ratio on changing \(u\) from \(2m\) to \(2n\) tends to \(2n/m-1\). With \(K_{A,j}=K_A(j;2j,2j,2j)\),
\[
 \frac{K_{A,n}}{K_{A,m}}\to (2n/m-1)^3,\qquad
 \frac{K_{A,n}/(2n)^3}{K_{A,m}/(2m)^3}\to(2-m/n)^3 .
\]
Taking \(n/m\) arbitrarily large proves sharpness of the uniform constant. The factor eight is a supremum as the width ratio grows, since \((2-m/n)^3<8\) at each finite ratio. The abstract construction at \(m=1\) has no correction factors and already realizes the fixed-pair ratios. For \(m>1\) the construction approaches the ratios and we need no assertion on exact attainment. In the limit \(K_{A,m}\) tends to \(m^4\log2\), well above the small-cost hypotheses in YM-R134.

### 3. A bounded local spin action at reference size one

On the four-dimensional periodic sites take independent uniform binary spins \(s\) with arithmetic in \(\mathbb F_2\). For the unit shifts \(U_i\) put \(D=\prod_i(I+U_i)\). Use the bounded local action per cell given by the output bit of \(Ds\), so the weight is \(e^{-J|Ds|}\) for Hamming weight and \(J\ge0\). This prescription is symmetric in all axes, including periods one.

In any time direction let \(W_s\) denote the slice volume, \(E\) the product of the other differences, and \(a,b\) two binary slices. The matrix
\[
             2^{-W_s} e^{-J|E(a+b)|}
\]
has strictly positive entries at finite coupling. It is positive semidefinite by pulling back the tensor power of the two by two matrix with diagonal one and off-diagonal \(e^{-J}\) along \(a\mapsto Ea\). Its trace powers give the desired partitions, including at time length one. Its largest level is simple by strict entry positivity. At \(J=0\) the matrix has rank one.

At \(J\to\infty\) the partition converges to the probability of \(Ds=0\), namely \(2^{-\operatorname{rank}D}\). The cyclic difference at length \(x_i\) has the constants as kernel, so the tensor product has rank \(\prod_i(x_i-1)\). This realizes the preceding limiting ratios for \(m=1\). There is also a single explicit sequence. With \(J=32 n^4\) the absolute partition error is at most \(e^{-J}\) and the limiting partition is at least \(2^{-(2n)^4}\) on all boxes in the comparison. The resulting log errors are at most \(e^{-J}2^{(2n)^4}\) and tend to zero.

## Not done / not checked

GAP: (1) generally allows degenerate top levels and does not prescribe a single local action as \(A\) varies. The local construction handles the uniform constant with reference size one. Neither example proves that the finite Wilson inequality is sharp for gauge fields or at physically tuned sizes. A stronger conclusion may use structure beyond the separate moments.

## Resume here

Look for a Wilson-specific lower bound on the nonnegative slacks discarded in the one-axis proof. The density estimate alone controls a logarithm of the number of levels, whereas the seed needs an absolute bound on the excited contribution.

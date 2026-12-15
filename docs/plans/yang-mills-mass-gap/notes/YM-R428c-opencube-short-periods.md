# YM-R428c L5f. Short periods and the number of states needed for a thermal trace

## Result and scope

Consider the **open** spatial Gaussian comparison of
[R83](YM-R83-growing-gaussian-spatial-gluing.md) and
[L5a](YM-R428c-opencube-gaussian.md). Include the vacuum.
Write \(R_f\) for the minimum total rank retaining a fixed
fraction \(0<f<1\) of the trace at period p. A state means
one dimension, including multiplicities. Use natural logarithms.

Let \(u=p/L\) tend to zero. For the limiting oscillators
of [L5c](YM-R428c-opencube-ranks.md), or on the finite
open lattice with \(p\to\infty\), the rank satisfies
\[
             \log R_f\sim {4\pi^2\over15} u^{-3}.           \tag{1}
\]
The unrestricted and global color-singlet ensembles have
the same leading term. Their partition functions differ by
a factor tending to zero. The more precise rank formula in §3
includes the change with f. It also applies at fixed positive
lattice period with the finite dispersion in the coefficients.

Under the even Schatten estimate in L5a, the same rank laws
hold for the **physical open Wilson transfer** at even integer
p and sufficiently fast growth of \(\beta\), specified in §4.
Projection onto the leading Gaussian states, restricted to the
compact chart, attains the same asymptotic accuracy. These are
proposed deductions for review. In particular, (1) at an aspect
tending to zero is not a numerical estimate at \(u=1/4\).
There is no mass conclusion, logarithmically tuned comparison
or obstruction to a local tensor network of fixed bond dimension.

The free-gas entropy constant, the saddle at the identity of
the color group and the information-spectrum method have
precedents. See [Gorenstein, Lipskikh, Petrov and Zinovjev on the color constraint](https://doi.org/10.1016/0370-2693(83)90988-7),
[Auberson et al. on gas partition functions and state densities](https://doi.org/10.1063/1.527082)
and [Hayashi on second-order fixed-length coding](https://arxiv.org/abs/cs/0503089).
Below the geometry, the color integral, the quantile and the
comparison to the restricted Wilson subspace are treated directly.

## 1. Dispersion and sums

Use nonnegative integer triples k with
\(m_k=(\#\{i:k_i>0\}-1)_+\). Each copy carries one vector
of three colors. Omit zero multiplicities. Put
\[
 x_k=\pi u|k|\quad\hbox{in the infinite list},\qquad
 x_k=2p\,\operatorname{arsinh}\sqrt{\sum_i
      \sin^2(\pi k_i/(2(L+1)))}\quad(0\le k_i\le L)
\]
in the finite list. In the latter set \(a=p/(L+1)\), and in
the infinite list \(a=u\). We also allow fixed \(p\ge1\)
in the finite list, always with \(a\to0\).

Let \(q=e^{-x}\), \(b(x)=q/(1-q)^2\),
\(g(x)=-\log(1-q)\), \(e(x)=xq/(1-q)\).
Define
\[
 F=3\sum m_k g(x_k),\quad M=3\sum m_k e(x_k),\quad
 V=3\sum m_k x_k^2 b(x_k),\quad D=\sum m_k b(x_k).
\]
Thus F is the log of the vacuum-normalized unrestricted
partition function. M and V are the mean and variance of
the total dimensionless energy in that ensemble.
All four sums are of order \(a^{-3}\), including for fixed p.

Indeed \(c a|k|\le x_k\le C a|k|\) with absolute constants
by the elementary sine and inverse hyperbolic sine bounds.
At radius j through j+1 the number of labels is \(O((j+1)^2)\)
by enclosing unit cubes. The most singular summand is
\(O((a|k|)^{-2})\) at zero. The product of \(a^3\) and its
sum below \(a|k|\le\delta\) is \(O(\delta)\), while all
large-radius tails after rescaling decay exponentially.
A box with all \(ak_i\) between 1/4 and 1/2 gives the
lower bounds. These arguments also justify convergence by
Riemann sums away from zero and then removing both cutoffs.
For fixed p the integration region is \([0,p]^3\), each
sine has argument \(\pi y_i/(2p)\), and multiplicity is
two in the interior. The boundary has zero limiting measure.

For the infinite list and for \(p\to\infty\), the rescaled
coordinate \(y=ak\) has limiting energy \(\pi|y|\) on the
positive octant. Put \(A=\pi^2/15\). Then
\[
 a^3(F,M,V,D)\ \longrightarrow\ (A,3A,12A,1/3).         \tag{2}
\]
For example the F integral is \(3\pi\int_0^\infty
r^2g(\pi r)\,dr=6\zeta(4)/\pi^2\). The M and V integrals
follow by parts or by differentiating the integral under a
positive dilation. For D the radial integral is
\(\pi\int_0^\infty r^2 b(\pi r)\,dr=2\zeta(2)/\pi^2\).
All the positive series can be integrated by monotone convergence.

## 2. The cost of the color constraint

Write W for the singlet trace at the same normalization.
Haar integration over the rotation angle gives
\[
 {\cal P}=W e^{-F}
  ={1\over\pi}\int_0^\pi(1-\cos\theta)
  \prod_k[1+2b(x_k)(1-\cos\theta)]^{-m_k}\,d\theta.
\]
This is the adjoint rotation, so the two central elements
of SU(2) are already accounted for. For all the limits above
\[
 {\cal P}\sim {D^{-3/2}\over 8\sqrt\pi}.                 \tag{3}
\]
In particular \({\cal P}\sim 3^{3/2}u^{9/2}/(8\sqrt\pi)\)
in (2). To see the constant, change variable to
\(t=\theta\sqrt D\). At fixed t the largest argument added
to 1 tends to zero since \(\max b/D=O(a)\), and the sum of
these arguments with multiplicities tends to \(t^2\).
Consequently the logarithm of the product tends to \(-t^2\).
The box used for the lower bounds in §1 gives at least
\(c a^{-3}\) modes with b bounded above and below by positive
constants. They bound the product by \(e^{-c'D\theta^2}\)
throughout the integration interval. Thus the rescaled integrand
after multiplication by \(D^{3/2}\) is dominated by a constant
times \(t^2 e^{-c't^2}\), and tends to \(t^2 e^{-t^2}/(2\pi)\).

These bounds are uniform when all x are multiplied by any
factor in [1/2,2]. In particular, for factors tending to one,
the ratio of the corresponding D sums tends to one. This
also follows by differentiating b under such a dilation.
The absolute sum of \(m_k x_k b'(s x_k)\) is
\(O(a^{-3})\) uniformly in this range by the same bounds
at zero and infinity. This observation allows (3) to be
used for a small change of temperature without differentiating
an asymptotic equivalence.

## 3. Quantiles including their dependence on the target

Let X be the total dimensionless energy, sampled once under
the full normalized **singlet** weights. With argument s
denoting multiplication of all x by s, its centered moment
generating function at real t is
\[
 e^{-tM/\sqrt V}
 e^{F(1-t/\sqrt V)-F(1)}
 {{\cal P}(1-t/\sqrt V)\over{\cal P}(1)}.
\]
The last ratio tends to one by §2. The first and second
derivatives of F at 1 are \(-M,V\). On [1/2,2] the third
derivative is bounded in absolute value by \(C a^{-3}\),
since \(x^3 |g'''(sx)|\) is bounded at zero and has an
exponential tail. Taylor expansion therefore gives limit
\(e^{t^2/2}\). The moment generating function criterion
gives a standard normal limit. For information per sampled
state \(I=X+\log W\), the same limit holds for
\((I-F-M)/\sqrt V\), since \(\log{\cal P}=O(|\log a|)\).

Let \(\Phi\) be the standard normal distribution function.
For a rank r, the best possible mass is at least
\(\Pr(I\le\log r)\) and at most
\(\Pr(I\le\log r+h)+e^{-h}\) for \(h>0\). The first
bound counts at most r states and the second bounds each
remaining selected weight by \(e^{-h}/r\). With
\(h=V^{1/4}\), both bounds tend to \(\Phi(z)\) whenever
\((\log r-F-M)/\sqrt V\to z\). Taking ranks on either
side of the target yields, even with ties,
\[
 \boxed{\log R_f=F+M+\sqrt V\,\Phi^{-1}(f)+o(\sqrt V).}     \tag{4}
\]
The proof with \({\cal P}=1\) gives the same precision
without color projection. This does not determine the ratio
of the ranks below the scale \(\sqrt V\) in their logarithms.

For the infinite list (4) can be given entirely in constants.
For a radial function \(h=g+e\), the sum with multiplicity
\(m_k\) is a quarter of the full nonzero lattice sum minus
\(3/2\) times the positive single-axis sum. The latter
is \(O(u^{-1})\) by monotonicity and integrability.
Use cubes of side u centered at the lattice sites after
rescaling. Outside a fixed number of central cubes the error
of the midpoint rule for \(h(\pi|y|)\), after division by
the cell volume, is bounded by \(C u^2\) times a local
Hessian supremum. The Hessian is \(O(|y|^{-2})\) at zero
and exponentially decreasing at infinity. Summing the errors
gives \(O(u^{-1})\). The skipped central cells cost at most
\(O(1+|\log u|)\). This gives \(F+M=4Au^{-3}+O(u^{-1})\),
with **no** surface term of order \(u^{-2}\). Hence
\[
 \log R_f=4Au^{-3}+\sqrt{12A}\,\Phi^{-1}(f)u^{-3/2}
                +o(u^{-3/2}).                            \tag{5}
\]
At finite L, replacing the dispersion by \(\pi a|k|\)
changes \(F+M\) by \(O(a^{-3}p^{-2})\) for growing p.
Indeed \( \big|x_k-\pi a|k|\big|\le C (a|k|)^3/p^2\) by Taylor's
inequality on the compact range of sine arguments, and
\(|h'|=x b(x)\). Comparability with \(a|k|\) makes the
summand error \(O(p^{-2}(a|k|)^2 e^{-c a|k|})\).
The missing tail beyond \(k_i=L\) costs at most
\(C a^{-3}e^{-c p}\). Thus (5) holds with a in place of u
if \(p^2a^{3/2}\to\infty\). Otherwise use (4) with the
finite sums. Formula (1) needs only (2) and (4).

## 4. When this comparison transfers to Wilson

This step is conditional on L5a (2). Take even integers
\(p\ge2\), \(p/L\to0\), and assume
\[
        {p L^4\over\sqrt\beta}\,a^{-9/(2p)}\to0.           \tag{6}
\]
This implies the large-coupling hypothesis of L5a. When
\(p\to\infty\), any \(\beta\ge c L^{10}\) with fixed c>0 suffices for
(6), by \(p/L=O(a)\). No claim of necessity is intended.
For fixed even p use (6) itself.

On the common physical Hilbert space let T and G be the
extended Wilson and singlet Gaussian transfers. Write
\(G_0\) for the Gaussian *before* singlet projection.
Compression of the error in L5a, followed by (3), gives
\[
 d={\|T-G\|_p\over\|G\|_p}
 \le C{L^4\over\sqrt\beta}{\|G_0\|_p\over\|G\|_p}
 = C{L^4\over\sqrt\beta}{\cal P}^{-1/p}
 = o(1/p).                                                \tag{7}
\]
The ratio uses the same Gaussian vacuum scalar on both
spaces. The proof does not divide the rooted error by the
projected norm for free.

Write \(B_R(X)\) for the fraction of \(\mathrm{Tr}\,X^p\)
captured by the top R eigenvalues of a positive X. The
supremum over rank R projections P of
\(\|PXP\|_p/\|X\|_p\) is \(B_R(X)^{1/p}\) by min-max.
For each P the two normalized norms differ by at most \(2d\),
by first comparing numerators with denominator \(\|G\|_p\)
and then changing the denominator. The p-th powers differ
by at most \(2pd\). In particular
\[
 |B_R(T)-B_R(G)|\le 2pd,\qquad
 0\le B_R(T)-{\mathrm{Tr}[(P_G T P_G)^p]\over\mathrm{Tr}\,T^p}
       \le 4pd,
\]
where \(P_G\) selects any first R states of G. The bounds
are uniform in R. To implement this in the compact chart,
restrict the selected Gaussian states to the chart and
orthogonalize the resulting span. This can only improve the
numerator. Indeed if J is the chart projection and Q the
span projection, then \(T=JTJ\) and
\(P_G T P_G=(J P_G)^* Q T Q (J P_G)\) with \(J P_G\)
a contraction. The chart commutes with global rotations.
Loss of linear independence can be handled with a span
of dimension at most R.

Consequently at \(\log R=F+M+z\sqrt V+o(\sqrt V)\) the
optimal physical retention and that of the restricted
Gaussian subspace both tend to \(\Phi(z)\). The rank
bracketing in §3 gives (4) for Wilson. In the joint regime
(2) this proves (1) under (6). These conclusions concern
the trace of a repeated compression on one total slice.
No economical local decomposition of the Gaussian modes
is supplied by this argument.

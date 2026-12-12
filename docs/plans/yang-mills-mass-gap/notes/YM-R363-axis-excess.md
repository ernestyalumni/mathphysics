# YM-R363 | Charge the spatial propagation to the excess over a normalized trace

## Result

Use a fixed isotropic periodic Wilson law at the same bare parameter \(t\) for every geometry. Write
\[
 \begin{split}
 g(u,v,w,z)&=\log Z_t(u,v,w,z),\\
 K(h;n,t)&=2g(h,2n,2n,2n)-g(2h,2n,2n,2n),\qquad K_b=K(b;b,t).
 \end{split}
\]
Either the ordinary Wilson integral or the normalization by a common per-site factor gives the same costs below. Use integer lengths \(n,h\ge b\ge2\). In addition to \(K_b\) use the transfer **along a different axis** of the shorter of its two boxes. Put
\[
 F(u)=g(u,b,2b,2b),\qquad G(u)=g(u,2b,2b,2b).
\]
For \(H=F,G\), let \(p_H\) be the log top eigenvalue of the corresponding positive transfer with those three unchanged transverse periods, and write \(z_H(j)=H(j)-j p_H\). Thus \(z_F(2b)\) is the log normalized trace in the \(2b\) direction of the box with sides \(b,2b,2b,2b\). Define
\[
                 D_b=K_b-z_F(2b),\qquad x=2n/b .
\]
Then
\[
 \boxed{\begin{aligned}
  0\le D_b
     &= b(2p_F-p_G)+z_G(b)-z_G(2b)\le K_b,\\
  0\le K(h;n,t)
     &\le (x-1)^2\big(K_b+(x-2)D_b\big),\\
  0\le \frac{K(h;n,t)}{(2n)^3}
     &\le \frac{D_b}{b^3}+\frac{K_b}{2n b^2}.
 \end{aligned}}                                                       \tag{1}
\]
Both contributions to \(D_b\) on the first line are nonnegative. The possible improvement on YM-R165 (1) comes from retaining the normalized trace before extending **one** spatial axis.

For instance, at \(t\to\infty\) let \(b\) be even and comparable to \(c\sqrt t\) for fixed small \(c>0\). If at these same lengths
\[
 K_b\le \tfrac32\log t+\log\log t+C,\qquad
                 z_F(2b)\ge \tfrac32\log t+\log\log t-C,            \tag{2}
\]
then
\[
 \boxed{\quad
        \frac{K(h;n,t)}{(2n)^3}
        \le C'\left(t^{-3/2}+\frac{\log t}{nt}\right).
       \quad}                                                        \tag{3}
\]
In particular the logarithmic loss is absent when \(n\ge\sqrt t\log t\). Only an **upper** bound on the ordinary cost and a **lower** bound on the log normalized trace are needed. Both inputs in (2) require justification. YM-R354 alone supplies neither at these widths.

## Labels

**conjectured**. Finite paper inequality. Assume the same finite-parameter Wilson transfer and axis hypotheses as in YM-R165 for all spectator lengths. In particular, the integral with any direction as time \(j\ge2\) is the trace of the \(j\)-th power of a nonzero positive compact operator with square trace class and a positive top eigenvalue represented in that trace. The one-site normalization, if used, scales this operator by a fixed positive factor at each fixed transverse geometry. Isotropy interchanges lengths even on nonsquare tori. The log moment is convex, the doubling cost is nonnegative and nonincreasing in time, and the one-axis comparison of YM-R165 holds for arbitrary positive spectator lengths. There is no formal replay or numerical test. The last deduction is conditional on the two estimates in (2).

## Evidence

### 1. Two nonnegative excesses

The positive compact transfer descriptions on these tori give, for \(j\ge2\),
\[
 z_H(j)=\log\sum_i(\lambda_i/\lambda_{\max})^j\ge0 .
\]
Here the eigenvalues are those of the particular transfer for \(H\). Hence \(z_H(j)\) decreases in \(j\) and \(H(j)/j\to p_H\). The ground multiplicity need not be one for these two facts. For every integer \(u\ge2\) the time-doubling inequality with spatial lengths \(u,2b,2b\) gives \(2F(u)-G(u)\ge0\), by interchange of axes. Dividing by \(u\) and taking the limit gives \(2p_F-p_G\ge0\).

By symmetry \(F(2b)=G(b)\). Therefore
\[
 \begin{split}
 D_b&=2G(b)-G(2b)-F(2b)+2b p_F\\
    &=G(b)-G(2b)+2b p_F
      = z_G(b)-z_G(2b)+b(2p_F-p_G).
 \end{split}
\]
This proves the first line of (1). Adding any term proportional to volume to \(g\) leaves \(D_b\) unchanged. Such a term shifts \(p_G\) by twice the shift in \(p_F\).

### 2. Extend one axis first

For \(u\ge2b\), monotonicity of \(z_F\) gives an upper line for \(F\), and log convexity of the moments gives a lower line for \(G\):
\[
 F(u)\le F(2b)+(u-2b)p_F,\qquad
 G(u)\ge G(2b)+(u-2b)\frac{G(2b)-G(b)}{b}.
\]
The second inequality is the discrete secant comparison in YM-R165. Thus
\[
 2F(u)-G(u)\le K_b+(u-2b)\frac{D_b}{b}.                            \tag{4}
\]
With one more time length available one can replace \(D_b\) on the right of (4) by the smaller
\[
 \widetilde D_b=b(2p_F-G(2b+1)+G(2b))
   =b(2p_F-p_G)+b(z_G(2b)-z_G(2b+1)).
\]
Indeed for \(u\ge2b+1\) all later increments are at least \(G(2b+1)-G(2b)\), which itself is at least the preceding secant slope. Equality of the lines at \(u=2b\) handles that case. Thus \(0\le\widetilde D_b\le D_b\), and the replacement also works in the propagation bounds of (1). This refinement is not needed in (3).

The price of any subsequent elongation in this first direction is governed by the excess, whereas the initial cost remains \(K_b\). Replacing \(p_F\) by the elementary upper bound \(F(2b)/(2b)\) would give only the previous multiplier \(x-1\) at \(u=2n\).

Keep the first spatial length equal to \(2n\), the shorter time equal to \(b\), and extend the next spatial axis from \(2b\) to \(2n\). The single-axis comparison of YM-R165 Section 1 applies with arbitrary spectator lengths \(2n,2b\). It incurs \(x-1\). Extend the last spatial direction with spectator lengths \(2n,2n\) at the same price. Finally increase the shorter time \(b\) to \(h\) by the nonincreasing time cost at fixed spatial periods. This gives the second line of (1). The last line follows from \((x-1)^2\le x^2,\ 0\le x-2\le x\) and \(x^3b^3=(2n)^3\). Under (2) we have \(D_b\le2C\), giving (3).

### 3. What a finite trace list says about the missing input

The quantity being subtracted has a positive series representation. Put \(K_F(j)=2F(j)-F(2j)\). For integers \(r\ge1\),
\[
 z_F(2b)=
       \sum_{s=0}^{r-1}2^{-s-1}K_F(2^{s+1}b)
                    +2^{-r}z_F(2^{r+1}b).                           \tag{5}
\]
This follows by unfolding \(K_F(j)=2z_F(j)-z_F(2j)\). The remainder is between zero and \(2^{-r}K_F(2^{r+1}b)\) by monotonicity, and tends to zero at fixed \(b,t\). The formula does not change any spectator length. In particular it is not a list of values of \(K_{2^s b}\).

If the costs in this list are known to be at least a common \(A-C\) for the displayed \(r\) terms, with \(A=\tfrac32\log t+\log\log t\), the resulting guaranteed lower bound is \((1-2^{-r})(A-C)\). A fixed number of terms leaves a growing allowance \(2^{-r}A\). Taking \(r\) of order \(\log_2 A\) would suffice, but would require controlling elongated tori up to aspect of order \(A\).

This issue is real for positive spectra. On a finite space with counting measure take a diagonal spectrum \(1,N^{-\delta/(2b)},\ldots,N^{-\delta/(2b)}\) with \(N\) repeated small entries and \(0<\delta<2^{-r}\). Conjugate so the top vector is uniform, giving the strictly positive symmetric matrix
\[
       N^{-\delta/(2b)} I+
        (1-N^{-\delta/(2b)})\frac{{\bf1}{\bf1}^*}{N+1}.
\]
Then \(z_F(2^{s+1}b)=\log(1+N^{1-2^s\delta})\). For \(0\le s<r\), \(K_F(2^{s+1}b)=\log N+o(1)\) as \(N\to\infty\), yet \(z_F(2b)=(1-\delta)\log N+o(1)\). This example concerns a single transfer family. It is no counterexample to isotropic Wilson dynamics or to an argument using other geometries.

## Not done / not checked

GAP: Neither (2) nor the needed elongated-torus hypotheses have been derived here. Even (3) would give a growing bound of order \(M^3/(\log M)^{3/2}\) for the total cost at \(n=h=L_0 M,\ t\asymp\log M\) and fixed positive \(L_0\). The comparison supplies no physical seed, continuum limit or mass gap.

## Resume here

Test the lower bound in (2) by a direct operator norm estimate at fixed aspect, using a spatial observable or a measurable tag on a segment of the ring. Verify that the estimator is insensitive to gauge representatives and that its rare failures survive the operator norm bound.

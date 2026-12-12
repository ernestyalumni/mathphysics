# YM-R168s | Sharp pressure constants and a scale-invariant transfer example

## Result

Under permutation symmetry and positive axis moment limits, the factors \(15,8,1/2\) in YM-R168 cannot be improved. There is also a single example with simple leading eigenvalue in every direction, on which
\[
       D(m)=\frac{\log 2}{24}<\frac1{34},
       \qquad K_m>\frac1{17}\quad\text{for every integer }m\ge1.      \tag{1}
\]
Thus the relaxed **strip** tolerance of YM-R168 cannot just be applied to the cube, even allowing an arbitrary change of width.

## Labels

**conjectured**. Analytic controls, developed with a parallel Codex investigation. No formalization or measurements. The example in (1) supplies a symmetric family of transfer spectra. We do not construct a common local lattice action, gauge theory or counterexample to a Wilson estimate.

## Evidence

### 1. Sharpness at a fixed width

Use \(V=\prod_i x_i\), \(p_\infty=\lim_{k\to\infty}k^{-4}\log Z(k,k,k,k)\) and \(A(x)=\log Z(x)-V p_\infty\). Write \(D(m)=A(m,m,m,m)\), \(E(m)=A(m,2m,2m,2m)\), \(K_m=2E(m)-D(2m)\). Multiplication of \(Z\) by a fixed exponential in the volume changes none of \(A,D,E,K\).

Fix \(m\). Use the positive sums \(Z_B\) of YM-R165s (1), with its integer correction parameter denoted by \(B\) here. At fixed \(B\) the leading factor \(2^{-\prod_i(x_i-m)}\) gives \(p_\infty=-\log 2\). There are only \(12(m-1)\) corrections and each contributes \(O(k^2 2^{-Bk(k-m+1)})\) to the cube logarithm for \(k\ge m\). Along any axis the coefficient of the leading power is \(2^{mP}\), \(P=\prod_{j\ne i}(x_j-m)\). When \(P<0\), a transverse period \(x_j<m\) supplies a correction with \(s=x_j\) contributing the constant integer \(2^{m^4 x_k x_\ell}\), sufficient to clear the denominator. Section 1 of YM-R165s gives all roles in the binomial expansion.

Now hold the periods fixed at or above \(m\) and take \(B\to\infty\). The corrections vanish from the logarithm, so
\[
     \frac{(D(2m),E(m),K_m)}{m^4\log2}\ \longrightarrow\ (15,8,1).
\]
Indeed the leading exponent on the strip is zero and that on the double is \(-m^4\). This proves sharpness of the two upper factors. In the opposite direction use \(Z=1+a^V\) with \(0<a<1\). Each axis has two positive powers with top one, and \(p_\infty=0\). Put \(z=a^{8m^4}\), so \(E(m)=\log(1+z)\), \(D(2m)=\log(1+z^2)\). Sending \(a\) to zero gives \(D(2m)/K_m\to0\), \(E(m)/K_m\to1/2\).

### 2. A transfer spectrum at every aspect

For \(v>0\) set \(\theta(v)=\sum_{k\in\mathbb Z}(-1)^k e^{-v k^2}\). The Gaussian Poisson identity (NIST Digital Library of Mathematical Functions, (20.7.33), at zero argument) gives
\[
 \theta(v x^2)=\frac{\sqrt\pi}{x\sqrt v}
            \sum_{j\in\mathbb Z} e^{-\pi^2(j+1/2)^2/(v x^2)} .
\]
Consequently \(0<\theta(v)\le1\), where the upper bound and \(1-\theta(v)\le2e^{-v}\) follow from alternating pairs. Define on four positive periods
\[
   \log Z(x)=\frac{V}{16\pi^2}\int_0^\infty
               v\left[1-\prod_{i=1}^4\theta(v x_i^2)\right]\,dv .    \tag{2}
\]
The bounds show convergence at both ends. This logarithm is symmetric and unchanged on scaling every length by the same factor, by a change of integration variable. In particular \(p_\infty=0\).

Choose time \(T\), write the remaining periods as \(X=(X_1,X_2,X_3)\), and let \(\Theta_X=\prod_{j=1}^3\theta(vX_j^2)\). Split the bracket in (2) as
\((1-\Theta_X)+(1-\theta(vT^2))\Theta_X\). The first contribution is \(T e_X\) for a finite number \(e_X\). For the second apply the Gaussian identity to the three spatial factors. With \(\rho_r^2=\sum_j(r_j/X_j)^2\) we need
\[
  \int_0^\infty v^{-1/2}e^{-\pi^2\rho_r^2/v-k^2 T^2 v}\,dv
       =\frac{\sqrt\pi}{kT}e^{-2\pi kT\rho_r}\qquad(k\ge1).
\]
For example set \(v=u^2\). For \(a,b>0\) the derivative in \(a\) of \(\int_0^\infty e^{-a^2/u^2-b^2u^2}du\) is \(-2b\) times itself by \(u=a/(bw)\). Its limit at \(a=0\) is \(\sqrt\pi/(2b)\). This proves the integral formula.

The two signs of \(k\), the eight signs of the three nonzero half-integers and the normalization in (2) leave coefficient one. For fixed \(X\), \(\rho_r\ge c_X\sum_j |r_j|\), so \(\sum_{r,k\ge1}e^{-2\pi kT\rho_r}/k\) is finite, with \(r\) running over positive half-integer triples. This absolute integral bound justifies the exchanges. Summing the alternating series yields
\[
    \log Z(T,X)=T e_X+
       \sum_{r\in(\mathbb N_0+1/2)^3}\log(1+e^{-2\pi T\rho_r}).       \tag{3}
\]
For positive integer time the product over finitely many modes is a finite sum of powers of the numbers
\(\exp(e_X-2\pi\sum_{r\in F}\rho_r)\), one per subset \(F\). The limit sums over finite subsets with counting multiplicities and converges already at time one. Only the empty subset gives the top level. This proves the required separate moment property in all four directions. Normalization to \(Z\le1\) on the positive integer domain is optional. Subtract \(V\log Z(1,1,1,1)\) in (2), using pressure monotonicity in YM-R168, and shift \(p_\infty\) accordingly.

### 3. Cube value

At the unit cube write the integral in (2) with \(v^{s-1}\) in place of \(v\), for \(s>2\). Let \(r_4(n)\) count signed ordered representations by four squares. Since \(k^2\equiv k\pmod2\), integration gives
\[
   \Gamma(s)\sum_{n\ge1}(-1)^{n+1} r_4(n)n^{-s}.
\]
The interchange is absolutely convergent here. Jacobi's identity \(r_4(n)=8\sum_{d\mid n,\ 4\nmid d}d\) appears in M. D. Hirschhorn, *A simple proof of Jacobi's four-square theorem*, J. Austral. Math. Soc. Series A **32** (1982), 61–67, (1.1), DOI 10.1017/S144678870002440X. Hence the unrestricted Dirichlet sum is \(8(1-4^{1-s})\zeta(s)\zeta(s-1)\), and the odd part is \(8(1-2^{-s})(1-2^{1-s})\zeta(s)\zeta(s-1)\). Twice the odd part minus the unrestricted sum is
\[
             8(1-2^{1-s})(1-2^{2-s})\zeta(s)\zeta(s-1).
\]
Let \(s\downarrow2\) by dominated convergence on the integral side, using \(v\) below one and \(8v^2e^{-v}\) above one for \(2<s\le3\). The integral tends to \(4\log2\,\zeta(2)\), using the unit residue at one (also immediate by integral comparison). With \(\zeta(2)=\pi^2/6\), the factor \(1/(16\pi^2)\) gives \(D(m)=\log2/24\) by scale invariance. Finally \(\log2<7/10\) by the first four terms of the exponential series, and \(7/240<1/34\).

### 4. Failure at every width

The term \(T e_X\) cancels in \(K_m\). Each mode in (3) contributes a positive term. At \(T=m\), spatial sides \(2m\), the mode \(r=(1/2,1/2,1/2)\) gives \(q=e^{-\pi\sqrt3/2}>1/21\) since \(\pi\sqrt3/2<3\) and \(e<11/4\). Its contribution satisfies
\[
  \log\frac{(1+q)^2}{1+q^2}
       \ \ge\ \frac{2q}{(1+q)^2}
       \ >\ \frac{42}{484}\ >\ \frac1{17}.
\]
Use \(\log(1+x)\ge x/(1+x)\) and increase of the middle rational function for \(0<q<1\). This proves (1). In fact the same lower bound exceeds \(3/50>\log(53/50)\).

## Not done / not checked

GAP: the exact boundary for an absolute cube test under separate moment assumptions is undetermined. This example does not preclude stronger theorems from the specific Wilson law. The sharp factors of section 1 concern the unrestricted range of costs.

## Resume here

Look for an additional property controlling the joint response to changes of several periods. Simple leading eigenvalues and vanishing correction per site do not by themselves exclude (2).

# YM-SEED71qc. Exact signed restoration along a Gaussian observation

## Result

Retain the original prefix h, sign A, joint reading X, common shift B and matrix D of SEED71qb. Write
\[
 Y=D^{1/2}(X-D^{-1}B),\qquad
 R=D^{-1/2}\left(DX-B+\nabla\log\rho(X)-M^{-\mathsf T}Z\right).
\]
Here \(Z\) is the actual Wilson action score in the movable directions, \(\rho\) the product stereographic Haar density and M the block chart derivative. Given the true experiment add independent standard normal noise G of the same dimension and let
\(U_t=e^{-t}Y+\sqrt{1-e^{-2t}}G\).
Then
\[
 \boxed{\displaystyle
 E(E[A\mid h,X]-E[A\mid h])^2
   =2\int_0^\infty e^{-2t}\,
              E\|\operatorname{Cov}(A,R\mid h,U_t)\|^2\,dt .}       \tag{1}
\]
The same identity works on every SEED71f restoration row with a simple coordinate choice. It gives a conditional operator-norm test for a scalar sign. Both a flat gauge model and a smooth binary example show how many coordinates can contribute to one direction.

## Labels

**Conjectured** pending independent review. **Source-claims** for SEED71f, g, q and qb. The PI suggested the conditional operator-norm test, checked the endpoint argument and supplied the smooth binary calibration. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in SEED71f-restoration SEED71g-row-tests SEED71q-stereographic SEED71qb-dense
do
    git show 24b49992b:"$N/YM-$f.md" | grep -n '^#'
done
~~~

### 1. Common-score identity

In fact take any finite-dimensional Y and \(A=\pm1\) with their original h. Assume \(E|Y|^2+E|R|^2<\infty\) and that \(E[R\mid Y,h,A]\) is the score of the conditional Y law relative to standard normal. In weak form, for smooth bounded vector tests with bounded derivatives,
\[
 E[R\cdot\psi(Y)\mid h,A]
             =E[Y\cdot\psi(Y)-\operatorname{div}\psi(Y)\mid h,A].
                                                                    \tag{2}
\]
It suffices to start with compactly supported smooth tests and take cutoffs by the moment bounds. These hypotheses follow for the stated Wilson choice from SEED71qb (6)–(7) and the pole estimates, conjugating by the affine transformation. The extra noise is independent also of R and h.

At time \(t>0\), the relative score at \(U_t\) conditional on h,A is \(e^{-t}E[R\mid h,A,U_t]\). Apply (2) with the Gaussian average of \(\psi(U_t)\) at given Y. The derivative term gains \(e^{-t}\), and Gaussian integration by parts on G supplies the remaining \(1-e^{-2t}\) contribution to the divergence in (2) for \(U_t\). Mixing gives the same statement without A. Differentiating the ratio for \(m_t=E[A\mid h,U_t=\cdot]\), the common Gaussian score cancels, giving
\[
            \nabla m_t(U_t)
                 =e^{-t}\operatorname{Cov}(A,R\mid h,U_t).          \tag{3}
\]

Let p be the density of \(U_t\) given h and write \(a=m_t p\) for its signed density. Both solve the same forward equation
\(\partial_t p=\Delta p+\nabla\cdot(xp)\).
The pointwise identity is
\[
 \partial_t(a^2/p)=\Delta(a^2/p)+\nabla\cdot(x a^2/p)
                                                -2p|\nabla m_t|^2 .
\]
Use a smooth spatial cutoff through radius L vanishing past \(2L\) on any compact interval inside \(0<t<\infty\). Spatial derivatives of the cutoff cost at most \(C(1+L^{-2})\) against the tail of p because \(|m_t|\le1\). They disappear by dominated convergence. The score square is integrable by (3) and conditional Cauchy. Thus the decrease of \(E m_t(U_t)^2\) is the integral of twice the squared gradient.

As \(t\downarrow0\), this square mean tends to \(E[E(A\mid h,Y)^2]\). The upper bound follows by projection through Y. For a lower bound use the variational supremum of \(E[2A g-g^2]\) over bounded h-measurable coefficients times bounded continuous functions of the observation and their finite sums. Such tests are dense at zero by the product sigma field and continuous approximation, and their values converge in second mean since \(U_t\to Y\) in the stated coupling. At infinity the gain over h is bounded by twice
\[
 I(A;U_t\mid h)\le I(Y;U_t\mid h)
              \le\frac{e^{-2t}E\|Y\|^2}{2(1-e^{-2t})}
\]
by binary Pinsker and the common centered Gaussian noise law as a reference. This proves (1).

### 2. Aggregate tests

The right side of (1) is at most
\[
 2\int_0^\infty e^{-2t} E\left[
    (1-m_t(U_t)^2)\|\operatorname{Cov}(R\mid h,U_t)\|_{\rm op}
                                                  \right]dt .      \tag{4}
\]
Apply scalar Cauchy on each unit projection at the given conditional law and take the supremum. The maximizing direction may depend on all conditioning data. A weaker bound is \(E\|R\|^2\). One may first replace R in (3)–(4) by its conditional expectation given \(Y,h,A\), since the noise is independent.

If a subspace L determined by h is disclosed through \(P_LY\), one can instead apply (1) to \(P_{L^\perp}Y\) with \(P_{L^\perp}R\) and enlarged history \((h,P_LY)\). Indeed (2) tested in the orthogonal complement gives the required identity since the complementary derivative fixes \(P_LY\). Work for each h in the corresponding Gaussian coordinates. In particular the remaining gain is bounded by
\[
                      E\|P_{L^\perp}R\|^2 .                       \tag{5}
\]
The squared update from revealing \(P_LY\) itself must be added for the total gain.

For **any** one row of SEED71f take \(h=\mathcal H_{i-1}\), A equal to S or the fixed parity T, and V the current link after the specified pivot reduction. Use \(Y=2\operatorname{Im}V/(\delta(1+\operatorname{Re}V))\) and
\[
 R=Y+\nabla\log\rho(Y)-M(Y)^{-\mathsf T}Z,\qquad
 Z_j=-\delta\, b\cdot(i_j V).
\]
Here b is the full staple with coupling included and \(i_j\) the j-th basis imaginary quaternion. All pins, A and b are measurable off V. The normalized Haar tilt is the exact conditional law given the rest. Thus (2) follows by Haar integration by parts as in SEED71q §4. The second moments are finite at each regulator by the chart pole estimate and \(|b|\le6\beta\). This choice may be expensive in (4).

Summing (1) over the original order gives exactly the sum of the centered omitted-law quotients in SEED71q (7), now over all restored links. Each auxiliary observation is made at the original earlier history and discarded before the next row, which uses the true V. One can also replace any consecutive group by one joint update with an invertible chart at its own initial history satisfying (2), since the endpoint square difference is unchanged. For S the total plus the initial bias square equals the true terminal square by SEED71f. This formula keeps every signed covariance before taking the norm. An upper bound on the full sum of (4) is a sufficient input, still open.

### 3. A flat two-sided calibration with a far sign

Consider one real color of the infinite plane model of SEED71qb. Set the pinned components to zero, with N openings of the same orientation in one level and diameter \(o(r)\). Write \(a_e^\infty\) for the uncut cochain and \(a_e^\chi\) for its translated cutoff there. In the real Hilbert space of square-summable faces, let \(\mathcal K_0\) be the closed span of curls of finitely supported cochains with zero tangential values on the plane. Put
\[
 B_e=d_1a_e^\infty,\quad B_e^\chi=d_1 a_e^\chi,\qquad
 \mathcal K=\mathcal K_0\oplus\operatorname{span}\{B_e\}.
\]
The half-space equations give \(B_e\perp\mathcal K_0\). The cutoff difference \(B_e^\chi-B_e\) belongs to \(\mathcal K_0\) by square summability of the potentials and approximation preserving the zero boundary. The Gram of the \(B_e\) is D by the same equations.

Define the centered flat field by the Gaussian linear functional \(F(b)\) with covariance \(\langle P_{\mathcal K} b,P_{\mathcal K} b'\rangle\). This is the Maxwell curl model with the stated free variations. Write \(F(B)\) for the vector of evaluations. The hole vector is \(X=D^{-1}F(B)\), of covariance \(D^{-1}\), and \(Y=D^{1/2}X\). Indeed on each curl variation the boundary coordinate is given by this dual pairing. It is also given by a unit plaquette with only the one free boundary link, using a detour along j. The compact score vector is \(F(B^\chi)\), by Gaussian integration by parts. Therefore
\[
          R=D^{-1/2} F(B-B^\chi).
\]
This R is independent of Y and of its noisy observations, but can be correlated with a sign involving other fields. A sign of this residual alone need not be invariant under the compact variations.

For each e, \(\|B_e-B_e^\chi\|^2\le Cr^{-4}\) by summing the inverse fourth-power curl tail and the order \(r^{-4}\) annular cutoff error in four dimensions. In particular the trace of the residual covariance is at most \(CN/r^4\), by (4) of SEED71qb at one level. To see the sharp operator scale take \(z=N^{-1/2}{\bf1}\), \(b_z=\sum_e z_e B_e\). Restrict it to the tangential curls in one half at normal depths \(3r\) through \(4r\), writing b for that restriction. Then
\[
                     cN/r^4\le\|b\|^2\le CN/r^4 .                  \tag{6}
\]
The upper bound is Cauchy. For the lower, use the Fourier expression for the tangential curls. At depth h the squared integrand is
\[
     (\lambda-|q_l|^2)\alpha^{2h}
             \left|\sum_e z_e e^{-\mathrm i k\cdot x_e}\right|^2
\]
for the common link direction l. Restrict to a cone with \(|k|\asymp1/r\) and \(\lambda-|q_l|^2\ge c/r^2\). The phases differ by \(o(1)\), and \(\alpha^{2h}\) stays bounded below there. The volume is of order \(r^{-3}\), and there are order r depths. This proves (6). Since the compact curls vanish there, the unit direction \(D^{1/2}z/\|D^{1/2}z\|\) gives conditional operator variance at least \(cN/r^4\) also given \(U_t\), using \(D\le14 I\).

Now take the actual far reading \(L=F(b)\), \(A=\operatorname{sign}L\). Every compact variation fixes L. Thus (2) holds also with this sign supplied, by Gaussian integration by parts in the direction \(B_e^\chi\). For \(W=z^\top F(B)\), we have
\[
        E W^2\le14,\qquad E L^2\le\|b\|^2,\qquad
                       E LW=\langle b,b_z\rangle=\|b\|^2 .
\]
In particular L is nondegenerate. Gaussian regression gives \(E AW=\sqrt{2/\pi}\,E[LW]/\sqrt{E L^2}\). Since W is a function of the holes, Cauchy and (6) yield
\[
                E(E[A\mid X])^2\ge cN/r^4 .                       \tag{7}
\]
Thus in this flat model even a remote sign admissible for the compact integration by parts can attain the aggregate order. The upper bound by the trace has the same order. This is a model sign, with no identification with the Wilson connector.

### 4. A smooth conditional score with a surviving direction

As an independent calibration take standard Gaussian Y in N dimensions and
\[
 z=N^{-1/2}{\bf1},\qquad
      \Pr(A=a\mid Y)=(1+a\epsilon\tanh(z^\top Y))/2,\quad
         a=\pm1,\quad 0<\epsilon<1 .
\]
The exact relative score is
\[
       R=\frac{A\epsilon\,\operatorname{sech}^2(z^\top Y)}
                          {1+A\epsilon\tanh(z^\top Y)}\, z .
\]
Every coordinate has second moment \(O_\epsilon(1/N)\). The covariance given any \(U_t\) is supported on z, with positive eigenvalue there since the two signs still have positive conditional probabilities at every finite Y and give different coefficients. The total prediction gain is \(\epsilon^2 E\tanh^2(G_1)>0\), independent of N, with \(G_1\) a standard normal. Revealing the one direction z accounts for it all. This example allows a general conditional sign likelihood and makes no locality claim.

## Not done / not checked

**GAP:** Equations (1)–(5) have the actual signed weights. They give no small full-strip bound without controlling the conditional directions or their signed projections. The flat calculation tests one obstruction to using a single-row variance in place of an operator norm. Use the original test width \(s=\lceil L_{\rm phys}/a_{\rm lat}\rceil\), cutoff first at each issued index before the prescribed outer returns. No physical sign or gap conclusion follows.

## Resume here

In the actual dense patch try removing the orientation-wise common directions by a small number of explicit linear readings. Their own sign gain has to be included separately.

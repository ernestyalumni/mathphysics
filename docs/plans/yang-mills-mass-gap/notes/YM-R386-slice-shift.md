# YM-R386 | A shift of the transfer trace using one mean log return

## Result

Use the ordinary periodic fundamental \(SU(2)\) Wilson measure \(\mu\) with probability Haar, coupling \(t>0\), time \(m=2r\ge4\), and three spatial periods \(2n\). Let \(X\) be the spatial slice at Euclidean time zero and \(\rho\) its marginal. Keep every electric center sector. Put
\[
 A=T/\|T\|,\quad S_j={\rm Tr}\,A^j,\quad z_j=\log S_j,\quad
       K(m;n,t)=2z_m-z_{2m},
 \quad b=z_{m-2k}-z_m,\quad 1\le k<r,
\]
where \(T\) is the positive projected transfer at the fixed transverse geometry and coupling and \(k\) is integer. Define the bounded opposite-row score and its independent value by
\[
 F_m(x,x')=\frac{A^m(x,x')}{\sqrt{A^m(x,x)A^m(x',x')}},
 \qquad
 \Phi_\infty=-\log\iint F_m(x,x')\,d\rho(x)d\rho(x').
\]
Use stochastic heat on **all** original links for the unit round energy \(\int |df|^2d\mu\), and site gauge projection. At \(s>0\) let \(q_s(x,x')\) be the density relative to \(\rho\otimes\rho\) of \(X\) at the two stochastic endpoints in stationarity, with the projection. Equivalently, if \(k_s\) is the full heat kernel relative to \(\mu\) with this projection and \(\mu_x\) is the conditional law given \(X=x\), set
\[
 q_s(x,x')=\iint k_s(U,U')\,d\mu_x(U)d\mu_{x'}(U'),\qquad
 H_X(s)=\int\log q_s(x,x)\,d\rho(x).
\]
This is the observation of YM-R271 and YM-R300. We propose the direct estimate
\[
 \boxed{\displaystyle
 z_m\le\Phi_\infty\le
         H_X(s)+\left(10+c_{\rm sh}\frac{ts}{k^2}\right)b,
                            \qquad c_{\rm sh}=1440\sinh(2).}        \tag{1}
\]
In particular with \(0<s\le k^2/(c_{\rm sh} t)\),
\[
              z_m\le \frac{11}{12}z_{m-2k}+\frac1{12}H_X(s).       \tag{2}
\]
This compares normalized traces at two time periods on the same spatial torus, using one heat law at the **longer** period. For \(H_X\) the log precedes averaging. For \(\Phi_\infty\) the independent average precedes the negative log.

## Labels

**conjectured**. Paper argument using the finite cut and score estimates of YM-R366. The new steps preserve the field marginal in the trial and use a weight at both endpoints of the semigroup. No numerical measurement, continuum comparison or formal replay.

## Evidence

### 1. A trial with exactly the original field law

We spell out the change to YM-R366. The measure \(P=\mu\otimes\rho\) uses an external label \(y\) drawn from the spatial marginal. The Euclidean ring variable \(Y=X_r\) is still part of \(U\). Set \(C_i=(X_i,X_{-i})\) for \(i>0\), \(C_0=X\). Write \(\ell_i(U,y)\) for the density of \(Y\) given \(C_i\) relative to \(\rho\), evaluated at the label \(y\), and \(Q=\ell_k P,\ P_0=\ell_0 P\). These two measures both have first marginal \(\mu\), since each conditional density integrates to one in \(y\). Under \(Q\) the pair \(X,y\) has law \((P_0)_{X,y}\), by the cut Markov property.

Use the cuts \(Z_{i,u}\), likelihoods \(r_{i,u}\) of \(Q\) against \(P\) on the output and label, weights \(p_i,w\) and the function \(F\) of YM-R366 Sections 2–5. In particular
\[
 F(U,y)=\sum_{i=0}^{k-1}p_i\int_{-1}^1 w(u)
          \mathbb E_N\log r_{i,u}(y,Z_{i,u})\,du ,
\]
where the expectation integrates the independent Gaussian noise for that cut. The weights are probabilities with \(p_i\) proportional to \(\min(i+1,k-i)\) and \(w(u)=1-|u|\). Here \(F\) is a function of the entire field and label, distinct from \(F_m\). We use from YM-R366 (4)–(5) the inequalities
\[
  \mathbb E_P e^{4F/3}\ell_0^{-1/3}\le e^{2b/3},\qquad
  D(Q\Vert P)-\mathbb E_QF\le I_\mu(Y:C_k\mid X)\le2b .             \tag{3}
\]
They precede any choice of trial. In the second comparison one needs conditional separation of \(X,Y\) given the physical cut output. The output and label under \(Q\) have this physical joint law. In particular its information is at least \(I_\mu(Y:X)\).

Now take
\[
 Z(U)=\int e^{F(U,y)}d\rho(y),\qquad
 h(U,y)=e^{F(U,y)}/Z(U),\qquad R=hP,\qquad
                      \Delta=-\int\log Z\,d\mu .
\]
At a fixed finite geometry these functions are smooth and strictly positive where required, with finite bounds on the compact domains, using the Gaussian mixture regularity in YM-R366 Section 2. In fact \(Z(U)\le1\). Under \(Q\) the marginal of every \(Z_{i,u}\) equals that under \(P\) since \(Q_U=\mu\). Thus \(\int r_{i,u}(y,z)d\rho(y)=1\) for each output, using continuity and the positive Gaussian output density. Jensen on the cut, noise and amplitude gives the assertion about \(Z\).

For any probability \(\widehat R\ll P\) with \(\widehat R_U=\mu\) and finite divergence, the identity
\[
        D(\widehat R\Vert P)-\mathbb E_{\widehat R} F
                        =\Delta +D(\widehat R\Vert R)
\]
follows from \(\log h=F-\log Z\). Taking \(Q\) gives \(0\le\Delta\le2b\). Also \(\Delta=D(R\Vert P)-\mathbb E_R F\). Jensen with respect to \(R\) in (3) yields
\[
 \begin{aligned}
 D(R\Vert P_0)-4\Delta
      &=3\,\mathbb E_R\log\left(\frac{e^{4F/3}\ell_0^{-1/3}}h\right)\\
      &\le3\log\mathbb E_P e^{4F/3}\ell_0^{-1/3}\le2b .
 \end{aligned}                                                       \tag{4}
\]
In particular the full divergence is at most \(10b\). One cannot simply pull \(Z(U)\) outside an integral in the original global normalization formula.

### 2. Energy without differentiating a random normalization by an absolute bound

The path entropy estimate of YM-R366 (7) uses only the identity \(\Delta=D(R\Vert P)-\mathbb E_R F\), the first-law divergences against \(P,Q\) and the independent noise extension. The probability \(R\) can have an arbitrary label marginal. In detail, write \(D\) for the complete divergence against \(P\), \(D_{[i]}\) for that of the two adjoining levels, their crossing links and the label, \(d_i\) for the output and label, and \(\widetilde d_i\) for the latter against \(Q\). Then the identity
\[
 \Delta=\sum_i p_i\left(D-D_{[i]}+
             \int w(u)\big(D_{[i]}-d_i(u)+\widetilde d_i(u)\big)\,du\right)
\]
still holds. The inequalities for the chain, the two end cuts and posterior score in YM-R366 (7)–(10) compare a general first law with those fixed reference laws. In particular none requires constant \(Z\). They give
\[
 \sum_i p_i^2\int w(u)^2
           \mathbb E_{R,N}|\nabla_z\log r_{i,u}(y,Z_{i,u})|^2\,du
       \le20\Delta/M_*,\qquad M_*=\sum_i\min(i+1,k-i)\ge k^2/4 .
\]
The same full-link directional derivative estimate there, before differentiating the density, therefore gives
\[
                   \tfrac14\mathbb E_R |d_U F|^2
                         \le720\sinh(2)\frac{t}{k^2}\Delta .
\]
The derivative of \(\log Z(U)\) is exactly \(\mathbb E_R[d_U F\mid U]\). The conditional mean is the orthogonal projection in the field cotangent space, so
\[
 \boxed{\displaystyle
   \mathcal E(\sqrt h)=\frac14\mathbb E_R
                 |d_U F-\mathbb E_R[d_U F\mid U]|^2
         \le720\sinh(2)\,\frac{t}{k^2}\Delta .}                      \tag{5}
\]
There is no energy in \(y\) and no removal of temporal-link derivatives.

### 3. Weight the observed endpoints

For a smooth positive site-gauge-invariant weight \(v(x)\), let
\(f(U,y)=v(X)\sqrt{\ell_0(U,y)}\). It is gauge invariant in \(U\), so applying the projected heat at positive times to \(f\) agrees with ordinary heat and is continuous at zero. The label is held fixed. For \(\psi_u=e^{-u\mathcal L}f\), the integrated gradient identity gives
\[
 \frac{d}{du}\mathbb E_R\log\psi_u
   =\int|\sqrt h\,d_U\log\psi_u-d_U\sqrt h|^2dP-\mathcal E(\sqrt h)
                      \ge-\mathcal E(\sqrt h).
\]
This follows by differentiating and integrating \(-d_U(h/\psi_u)\cdot d_U\psi_u\). Symmetry and Jensen at \(s/2\) then imply
\[
 \log\langle f,e^{-s\mathcal L}f\rangle_P
       \ge 2\mathbb E_R\log f-\mathbb E_R\log h-s\mathcal E(\sqrt h)
       =2\mathbb E_\rho\log v-D(R\Vert P_0)-s\mathcal E(\sqrt h).      \tag{6}
\]
The final equality uses \(R_U=\mu\); a globally tilted field law would average \(\log v\) with the wrong weights.

By the opposite-slice formula of YM-R366 (3) the inner product of the two square-root likelihoods on \(\rho(dy)\) is exactly \(F_m(x,x')\). Thus the left side before log is
\[
                 \iint v(x)v(x')F_m(x,x')q_s(x,x')\,d\rho(x)d\rho(x').
\]
The compressed kernel is positive semidefinite with a smooth representative at \(s>0\). Indeed the conditional averages of the full half-time kernel are Gram vectors by the semigroup property and gauge projection. Its diagonal is at least one since the constant vector of unit norm has pairing one with each Gram vector. It is invariant under independent site gauges at its two arguments. Take \(v(x)=q_s(x,x)^{-1/2}\). Cauchy for these vectors gives \(v(x)v(x')q_s(x,x')\le1\). Since \(F_m\ge0\), the inner product is at most \(e^{-\Phi_\infty}\). Now (4)–(6) give the upper bound of (1). For the lower bound use the unitary equivalence of the \(F_m\) operator on \(L^2(\rho)\) with \(A^m/S_m\), so its quadratic form on the unit constant is at most \(1/S_m\). This proves (1), and moving the \(-11z_m\) term proves (2).

### 4. Finite consequence

At fixed \(n,t\), take even \(2\le h_0<\cdots<h_N\), \(h_i-h_{i-1}=2k_i\). For each \(i\) use the heat of its own period \(h_i\), with \(0<s_i\le k_i^2/(c_{\rm sh}t)\), and write \(H_i\) for the corresponding observed log return. With \(\alpha=11/12\), iteration gives
\[
        K(h_N;n,t)\le2\left(\alpha^N z_{h_0}
                   +(1-\alpha)\sum_{i=1}^N\alpha^{N-i}H_i\right).
\]
A parenthesis strictly below \(1/40\) suffices for \(K<1/20\). This sequence only keeps the transfer operator fixed. The law defining the heat changes with period. No spectral gap of an individual finite-dimensional diffusion is substituted for a joint estimate on the list of returns.

## Not done / not checked

GAP: The path score lemma and the finite Gibbs constructions used in the shift need their own checks. We have no estimate making the displayed sum small on the physical family. The conditional sufficient criterion does not establish a first seed, a continuum limit or a mass gap.

## Resume here

Test a weaker variational input by retaining only the \(X,y\) projection of the divergence and a smooth finite label approximation of the calibrated density. Check the factor lost if an unaveraged return is substituted.

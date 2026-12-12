# YM-R163 | Motion of the low levels and a moving physical length

## Result

There is a sufficient estimate for small Wilson cost using a **weighted relative derivative of the excitation energies**. It needs to hold only on the prescribed path and in a thin cost interval of relative width \(4/m\) at each integer size \(m\). It keeps the rate of decrease from increasing the time period in the comparison. The test has no explicit power of the four-volume. It does depend on the number and motion of excited levels. A version with uniform subcritical slack over all paths fails a scale check under the inputs of YM-R153.

## Labels

**conjectured** for this paper argument and the new criterion. Use the finite Wilson transfer setup in YM-R155 section 1 and the spatial growth calculation in YM-R134 (3)–(8). The premise excluding a vanishing physical length is used only for the final obstruction. A parallel Codex calculation suggested the ground-state transform and temporal dilation comparison. No control of the weighted derivative is assumed to be available in the actual Wilson law.

## Evidence

### 1. Spectral quantities in a fixed spatial box

Use the symmetric Wilson step \(T=T_t\) on spatial probability Haar at \(t\ge0\), with shifted action density \(e^{-tS}\) and the spatial half weights on both ends. It is a real positive semidefinite compact operator with strictly positive continuous kernel, and depends smoothly on the bare coupling in Hilbert–Schmidt norm. The factors come from the one-step Wilson integral, with the temporal links averaged. For positivity one can first expand the exponentiated real matrix inner product into tensor powers, apply the spatial weights, then project by the slice gauge average commuting with that kernel. Take the usual unnormalized step, or multiply by any smooth positive scalar. Let \(\lambda_0>0\) be its top eigenvalue and \(\phi>0\) its normalized real top eigenfunction.

For clarity, a maximizing unit eigenfunction has a constant sign by the strict kernel inequality for a function changing sign. Its integral equation gives strict positivity and continuity after choosing the positive sign. Orthogonality then excludes a repeated top level. Both the level and this eigenfunction vary differentiably at each fixed box. For example differentiate the eigenvalue and unit-norm equations by the implicit function theorem. On the orthogonal complement the linearized operator \(T-\lambda_0 I\) has bounded inverse by isolation of the top eigenvalue, and the normalization fixes the parallel component. The integral equation also gives differentiability into continuous functions. No estimate uniform in the spatial box is used here.

Write \(r_i=\lambda_i/\lambda_0\) for the positive normalized levels, listed with multiplicity including \(r_0=1\). All indexed excited-state sums below run over \(0<r_i<1\), with the zero-eigenvalue convention made explicit after (5). Use real orthonormal eigenvectors \(\psi_i\) at the current coupling, and set
\[
  \mu(dx)=\phi(x)^2\,dx,\quad
  Q(x,dy)=\frac{T(x,y)\phi(y)}{\lambda_0\phi(x)}\,dy,\qquad
  J(dx\,dy)=\mu(dx)Q(x,dy),\qquad f_i=\psi_i/\phi .
\]
The transition \(Q\) is reversible by symmetry. The function \(f_i\) has \(L^2(\mu)\) norm one and \(Q f_i=r_i f_i\). For every excited level introduce two probability measures
\[
 M_i(dx)=f_i(x)^2\mu(dx),\qquad
 N_i(dx\,dy)=\frac{(f_i(x)-f_i(y))^2}{2(1-r_i)}J(dx\,dy).
\]
The second normalization follows by expanding the square. Let \(l=\partial_t\log(d\mu/dx)\) and \(Y=\partial_t\log(dJ/dx\,dy)\). Both are bounded at fixed \(t\) and fixed spatial box. Define \(d_i=-\log r_i\) for \(i>0\), and the diagonal derivative
\[
 a_i=\langle\psi_i,\partial_t(T/\lambda_0)\psi_i\rangle,\quad
 U_i=\mathbb E_{M_i}l-\mathbb E_{N_i}Y,\qquad
 h_i=\frac{a_i}{r_i d_i}=\frac{e^{d_i}-1}{d_i}U_i.                     \tag{1}
\]
To prove the last equality, condition \(Y\) on either end to get \(l\), and expand
\[
 (1-r_i)\mathbb E_{N_i}Y
   =\mathbb E_{M_i}l-\int f_i(x)f_i(y)Y(x,y)\,dJ.
\]
Differentiating \(J\) **with the two test functions fixed** gives \(a_i+r_i\mathbb E_{M_i}l\) for the last integral, since each square-root marginal factor contributes half the marginal score. This proves \(a_i=(1-r_i)U_i\). For a simple level \(h_i=-\partial_t\log d_i\). For a repeated level use the diagonal entries above. We only use sums with equal weights within each eigenspace. They are basis independent since the summed diagonal derivatives are traces of compressions.

The same quantities can be written with a one-step mark. Take \(B(x,y)\) to be the conditional mean one-step action at fixed endpoints and \(\bar B=\int B\,dJ\). For the ordinary step \(\partial_t\log T(x,y)=-B(x,y)\), and the top eigenvalue equation gives \(\partial_t\log\lambda_0=-\bar B\). Thus
\[
 Y=-(B-\bar B)+\tfrac12(l(x)+l(y)),\qquad
 (I-Q)l=-2\,\mathbb E_J[B-\bar B\mid x],\qquad \int l\,d\mu=0 .        \tag{2}
\]
The same cancellation holds if the step is rescaled. Inverting \(I-Q\) at each box is legitimate on the mean-zero space. A quantitative inverse bound would already involve the unknown low spectrum. One can use the first definition of \(a_i\) to avoid this inverse entirely. No cost-free control of \(l\) is implicit in (1).

### 2. Two derivatives with the same weights

For real \(s\ge512\) keep the spatial size fixed, put \(R=T/\lambda_0\), and define
\[
 K(s,t)=2\log\operatorname{Tr}R^s-\log\operatorname{Tr}R^{2s},\quad
 \pi_i=r_i^s/\operatorname{Tr}R^s,\quad P=\sum_i\pi_i^2=e^{-K},
 \quad \sigma_i=\pi_i^2/P,\quad w_i=\pi_i-\sigma_i .
\]
The letter \(s\) is a spectral power. The endpoints at integer lengths use the actual Wilson partition. Direct differentiation gives
\[
 \begin{split}
 D:=-s\,\partial_s K &=2s\sum_{i>0} w_i d_i,\\
 \partial_t K &=2s\sum_{i>0} w_i d_i h_i,\qquad
 D=2H(\pi)-H(\sigma)-K,                                            \tag{3}
 \end{split}
\]
where \(H(p)=-\sum p_i\log p_i\). The entropy identity follows by substituting \(\log\sigma_i=2\log\pi_i-\log P\) and \(\sum w_i=0\).

Here are details justifying the traces without assuming differentiability of the sorted levels. For fixed \(s\), approximate \(s z^{s-2}\) uniformly on \([0,1]\) to error \(\delta\) by a polynomial \(p\). Use \(F(0)=0,\ F'(z)=zp(z)\). The trace difference between \(F(R)\) and \(R^s\) is at most \(\delta\|R\|_{\rm HS}^2/2\). The derivative of the polynomial trace is \(\operatorname{Tr}(F'(R)\dot R)\) by cyclicity. It differs from \(s\operatorname{Tr}(R^{s-1}\dot R)\) by at most \(\delta\|R\|_{\rm HS}\|\dot R\|_{\rm HS}\). These bounds are locally uniform, also for \(s\) in a compact interval by polynomial approximation with continuous coefficients there. Similarly \(z^s\log z\), set to zero at zero, is bounded after division by \(z^2\) and has a continuous such extension. This justifies (3), joint first derivatives and the chain rule on absolutely continuous paths in the stated range. Zero modes disappear, and \(a_0=0\) by the normalized eigenvalue equation.

If \(0<K<\log2\), then \(P>1/2\). Since \(\pi_0\ge P\), every excited \(\pi_i\le1-\pi_0<P\), so \(w_i>0\) there. Hence \(D>0\) and
\[
          \mathcal H(s,t)=\frac{\partial_t K}{D}
                     =\frac{\sum_{i>0}w_i d_i h_i}{\sum_{i>0}w_i d_i} . \tag{4}
\]
In particular a bound on \(U_i\) and a bound on \(\mathcal H\) are different statements. For example \(h_i/U_i\) where defined grows exponentially in \(d_i\) up to its denominator. There is no claim of a bounded supremum over arbitrarily small nonzero eigenvalues.

### 3. A sufficient path test

Choose integers \(B>L\ge512\), a fixed cost \(0<x\le 1/40\), and an absolutely continuous schedule \(\tau:[L,B]\to[0,\beta]\) from zero to the actual native coupling \(\beta\). Monotonicity is optional. Derivatives in \(t\) at zero are one-sided. There \(K(s,0)=0\), so the tested band excludes these points. On each interval \(m<s<m+1\) use the **fixed** spatial sides \(2m+2\) in (1)–(4), and evaluate at \(t=\tau(s)\). Require only for almost every \(s\) in the open band
\[
          x<K(s,\tau(s))<x(1+4/m)
\]
the inequality
\[
           s\tau'(s)\mathcal H(s,\tau(s))
               \le 1-\frac{27}{8}\frac{K(s,\tau(s))}{D(s,\tau(s))}.
                                                                         \tag{5}
\]
Equivalently write \(Z_s^*=\operatorname{Tr}R^s\). Without division by a possibly small eigenvalue, the test is
\[
 \sum_i\left(\frac{r_i^{s-1}}{Z_s^*}-\frac{r_i^{2s-1}}{Z_{2s}^*}\right)
             \left(-r_i\log r_i-s\tau'(s)a_i\right)
                   \ \ge\ \frac{27K}{16s}.                           \tag{5a}
\]
Indeed this is \((D-s\tau'\partial_t K)/(2s)\) on the left. It permits any orthonormal basis of the kernel, with \(0\log0=0\) and coefficients zero at \(r_i=0\). The ground term vanishes as well. Thus the same comparison can be made without following individual levels.

Then the ordinary Wilson cost on time length \(B\) and spatial sides \(2B\) satisfies \(K_B(\beta)\le x\).

Indeed, at time length \(m\) with spatial sides \(2m\) suppose the cost at \(\tau(m)\) is at most \(x\). This is true at the start since the zero-coupling step is rank one. Apply YM-R134 (7) and (8) at this single coupling, successively growing each spatial side by two. Its hypotheses are met since \(x<1/18\) and \(m\ge512\). Thus the cost at the left endpoint of our new interval, after the spatial moves, satisfies
\[
 K(m,\tau(m))\le x(1+9/(8m))^3 < x(1+4/m).
\]
In the open band the chain rule and (3)–(5) give
\[
       \frac{d}{ds}\log K(s,\tau(s))\le-\frac{27}{8s}.                \tag{6}
\]
The log cost is absolutely continuous on each closed subinterval where the cost stays positive. If the path starts at or below \(x\), consider a component above \(x\). Its left endpoint has cost \(x\). By continuity the first part lies inside the open band, and integrating (6) from the left endpoint by a limit gives a strictly negative log increment, a contradiction. A path starting in the band cannot hit the upper edge while staying above \(x\). If it stays above \(x\) until the right endpoint, integration would give
\[
         K(m+1,\tau(m+1))
            \le x(1+9/(8m))^3(1+1/m)^{-27/8}\le x,
\]
using \((1+u)^{9/8}\ge1+9u/8\). This proves the induction. It makes no differentiation across a spatial jump and does not require the cost to be monotone in the coupling.

For \(B=LM\) with mesh denominator \(M>1\), one possible schedule is \(\tau(s)=(\beta/\log M)\log(s/L)\). In that case \(s\tau'=\beta/\log M\) exactly. A nonlinear schedule with the same endpoints is equally admissible. If for **fixed** \(L,x\) such paths exist on arbitrarily large returned periods each with arbitrarily fine hits, the six-percent test holds there in the sense \(K_{LM}(\beta)\le\log(53/50)\), since \(x\le1/40<3/53\le\log(53/50)\). This is a sufficient condition at a fixed physical length only. No choice of path is known to satisfy (5) at the required endpoints.

### 4. The amount of decrease and a calibration obstruction

There is a simpler sufficient version if one has a margin. In the band,
\[
       D/K\ \ge\ \log(2/K)-138/1000.                                \tag{7}
\]
This is the one-spectrum bound YM-R134 (9), applied with values \(r_i^s\) at the current real \(s\) and with dilation parameter one. The hypothesis follows from \(x(1+4/m)\le(1+4/512)/40<68/1191\). For an infinite spectrum take truncations. The cost and the derivative converge by the summability used in (3), and there is strict slack at the calibration threshold. Thus the right side of (5) is positive. Given any \(0<\delta<1\), choose a fixed \(x>0\) small enough that
\[
       \log\frac{2}{(1+4/512)x}-138/1000\ \ge\frac{27}{8\delta}
            \quad\text{and}\quad x\le1/40 .
\]
Then \(s\tau'\mathcal H\le1-\delta\) on the path in its band suffices. Using the exact \(D/K\) in (5) can be less demanding when there are many excited levels.

A uniform bound over **all** couplings and widths with fixed slack cannot be the proof in the following setting. Suppose that at a fixed sufficiently late period, \(M\to\infty,\ \beta/\log M\to a>0\), and for some \(\eta>0\) there is a mesh-index threshold after which **simultaneously for all integers** \(512\le b\le\eta M\) one has \(K_b(\beta)>1/17\), as in YM-R153. The threshold precedes the choice of \(b\). If for some \(0<\zeta<1\), all sufficiently small fixed \(x>0\), all sufficiently large integer \(m\) for that \(x\), and **all** \(t\ge0,\ m<s<m+1\) in the band one had \(\mathcal H(s,t)\le(1-\zeta)/a\), we could choose \(0<\delta<\zeta\), then \(x\) as above and \(L\) past the threshold. Choose an exponent
\[
               (1-\zeta)/(1-\delta)<\nu<1,\qquad
 B=\lfloor L M^\nu\rfloor,\qquad
 \tau(s)=\beta\log(s/L)/\log(B/L).
\]
Since \(s\tau'\to a/\nu\), the sufficient condition holds eventually. This would put a cost below \(1/17\) at \(B=o(M)\), contradicting the input. In fact a single \(x\) suffices for this contradiction if \(\log(2/((1+4/512)x))-138/1000>27/(8\zeta)\). This permits a choice of \(\delta<\zeta\) satisfying the calibration. A statement only on the chosen physical path cannot be transferred to this shorter one without further information. This obstruction is conditional and does not require monotone running.

### 5. A single nonnegative weighting and its limitation

At fixed \(s,t\) in the band the positive sum
\[
 M_*=\sum_{i>0} w_i(1/r_i-1)
       =\frac{\operatorname{Tr}R^{s-1}}{\operatorname{Tr}R^s}
         -\frac{\operatorname{Tr}R^{2s-1}}{\operatorname{Tr}R^{2s}}
\]
is finite. Indeed the ground term vanishes and \(\sum w_i=0\). By (1) the derivative in (3) equals \(2sM_*\) times the mean of \(U_i\) with these normalized weights. If \(1/s<\gamma<1\) and \((1-\gamma)s\ge2\), then
\[
       s M_*\le\frac{1}{e(\gamma-1/s)}
                    \sum_{i>0}\pi_i^{\,1-\gamma}.                      \tag{8}
\]
For \(X_i=s d_i=\log(\pi_0/\pi_i)\), use \(s(e^{X_i/s}-1)\le X_i e^{X_i/s}\) and \(X_i e^{-(\gamma-1/s)X_i}\le1/(e(\gamma-1/s))\). Then \(\pi_i e^{\gamma X_i}=\pi_0^\gamma\pi_i^{1-\gamma}\le\pi_i^{1-\gamma}\). These excited sums can grow with the box. In particular an estimate on the response of each individual mode would still have to respect their multiplicity. Equation (5) instead keeps the actual temporal decay available in (3).

## Not done / not checked

GAP: no bound on (4) in the thin Wilson bands of (5) has been established at a physical length. The tilt and spatial changes are model-specific. Formula (2) does not establish a uniform Poisson inverse. Equation (8) does not bound the shorter trace by a volume-independent constant. The calibration obstruction uses the lower-length hypotheses of YM-R153, including their physical inputs. There is no physical seed or spectral-gap conclusion here.

## Resume here

Investigate the weighted discrepancy \(\sum w_i(d_i-s\tau' a_i/r_i)\) on the chosen path. The sufficient bound is \(27K/(16s)\) from below. Test any purported per-level shortcut on the product-chain obstruction of YM-R164 and retain the temporal entropy when it is large.

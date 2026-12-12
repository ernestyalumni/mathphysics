# YM-R150b | A test by one slice event and the rate that it sees

## Result

Given the same conditional time evolution as in YM-R149, the largest centered correlation of a single slice event detects precisely the nontriviality of the bounded sector of YM-R150. At any fixed positive scaled time where the optimum survives, every asymptotically optimal sequence of events has zero contact loss. The large-time decay rate of the optimum is the spectral threshold of this sector. A low eigenvalue of the generator in the full auxiliary space can be invisible to all bounded marks.

## Labels

**conjectured** for all the paper arguments below. The examples are abstract positive transfers. No evidence of a lower bound on a Wilson trajectory is claimed.

## Evidence

### 1. A finite optimization

Use the periodic box, averaging measure \(\pi\), kernels \(Q_k\), mesh \(M\), \(q=99/100\), and common ultrafilter of YM-R149 and YM-R150. The only seed assumption is their frequent joint inequality at the same regulator and coupling. For \(1\le k\le n\), define the real bilinear form
\[
 C_k(f,g)=\mathbf E_{2n} f(X_0)g(X_k) -\pi(f)\pi(g)
\]
for bounded Borel marks. It is positive semidefinite. Indeed the uncentered form is symmetric by time reversal and its diagonal is the sum of
\(\lambda_i^k\lambda_l^{2n-k}|(D_f)_{il}|^2/Z'\).
Center by subtracting means from both functions. This proves the assertion including any zero eigenvalues. Let
\[
 \alpha_k=\sup_A C_k(1_A,1_A).
\]
The events are Borel subsets of one slice. By Cauchy–Schwarz and integration of level sets, with real operator norms and \(P_\pi f=\pi(f)1\),
\[
 \alpha_k=\sup_{A,D}|C_k(1_A,1_D)|
 =\sup_{0\le f\le1} C_k(f,f)
 =\tfrac14\|Q_k-P_\pi\|_{\infty\to1}\le\tfrac14 .                    \tag{1}
\]
For the factor four take the two signs \(2\,1_A-1\) and \(2\,1_D-1\) in the dual norm. Conversely shift and scale any two unit-bounded real functions to \([0,1]\) and integrate their level sets. The upper bound follows from identical marginals and the variance bound on this interval.

One may restrict to continuous \([0,1]\) functions by regularity on the compact metric slice and \(L^2(\pi)\) contraction. At positive lag one may further restrict to site-gauge-invariant continuous functions. The joint density is invariant separately at its endpoints, so averaging a mark over the gauge group leaves its positive-lag covariance unchanged. Taking level sets again shows that invariant events give the same supremum. No locality radius is imposed. From YM-R150 (3) for \(2k\le n\),
\[
 \left|\alpha_{2k}-\tfrac14\|Q_k-P_\pi\|_{\infty\to2}^2\right|
 \le (2d_k+d_{2k}+\delta^2)/(4Z').
\]
Indeed \(Q_k^2-P_\pi=(Q_k-P_\pi)^*(Q_k-P_\pi)\) and the positive-form norm is the diagonal supremum by Cauchy–Schwarz.

### 2. Passing to positive time

Use \(\alpha(t)=\lim_{\mathcal U}\alpha_{k_r}\) whenever \(k_r/M_r\to t>0\). The finitely specified delay conditions hold on a member of \(\mathcal U\). Write \(P\) for the vacuum projection, and for bounded real families define
\[
 \Phi_t(f)=\langle (I-P)\Pi\eta_f,e^{-tH}(I-P)\Pi\eta_f\rangle .
\]
A Borel family with a common bound can be replaced by continuous functions with the same bound and \(L^2(\pi)\) error at most \(1/M\) on the selected boxes. Use a real approximation and truncate back into the original interval. This leaves all limiting correlations unchanged by Cauchy–Schwarz and also gives the same vector, since \(\nu\le Z'\pi\).

Every fixed \([0,1]\) family has limiting centered covariance \(\Phi_t(f)\le\alpha(t)\). Conversely choose events within \(1/M\) of their respective suprema. They attain equality in the limit. Thus
\[
 \alpha(t)=\max_{0\le f\le1}\Phi_t(f)
           =\max_{\substack{0\le a\le1\\a\in\mathcal A_0}}\Phi_t(a)
           \le \tfrac14 e^{-t\log(100/99)/L}.                        \tag{2}
\]
The second maximum uses \(a=E f\) of YM-R150, which has a representative in \([0,1]\). The bound uses the variance and the spectral theorem. In particular the limit is independent of the delays representing \(t\) for this one ultrafilter. Existence of this maximum in the quotient does not require finite-box attainment.

By density of the bounded real classes and their complex span in \(\mathcal K\) and injectivity of \(e^{-tH}\), the following are equivalent.

* \(\mathcal K\) has a vector orthogonal to the vacuum with nonzero norm.
* \(\alpha(t)>0\) at some positive time.
* \(\alpha(t)>0\) at every positive time.

The test can use only a variance of a periodic prediction by (1) and the estimate for \(2k\). A failure of one proposed event proves nothing about the optimum.

### 3. Optimizers at a positive value cannot hide contact variance

Fix \(t>0\) with \(\alpha(t)>0\) and take any family \(0\le f\le1\) achieving (2), including any sequence of asymptotically maximizing events. Write \(a=E f\). Both \(b=a(1-a)\) and \(c=ab\) are in \(\mathcal A_0\). Each of \(a\pm b,a\pm c\) takes values in \([0,1]\), since \(0\le c\le b\le\min(a,1-a)\). By (2) and the parallelogram identity
\[
 2\alpha(t)+2\Phi_t(b)=\Phi_t(a+b)+\Phi_t(a-b)\le 2\alpha(t),
\]
and similarly for \(c\). Hence \(\eta_b\) and \(\eta_c\) are vacuum multiples by injectivity and survival. But \(\eta_c=D_a\eta_b\), and \(\eta_a\) is nonconstant. Thus \(\eta_b=0\), so \(a\) is idempotent as a bounded class. Finally
\[
 \|\Pi\eta_f\|^2=\|\eta_a\|^2=\lim_{\mathcal U}\pi(a)
  =\lim_{\mathcal U}\pi(f)\ \ge\ \lim_{\mathcal U}\pi(f^2)=\|\eta_f\|^2 .
\]
Since \(\Pi\) is an orthogonal projection this forces equality, \(f=a\) as classes and zero contact loss. It also implies \(\lim_{\mathcal U}\pi(f(1-f))=0\). For an optimizing event one can choose the representative \(a\) by the positive periodic smoothing of YM-R150. It is invariant on the selected boxes. The events \(\{a>1/2\}\) then differ from the original events in probability by at most \(4\pi(|a-f|^2)\to0\) along \(\mathcal U\). This conclusion about contact fails without the positive optimum, as the independent-slice example in YM-R149 illustrates.

### 4. Which rate is visible?

If \(\mathcal K\ne\mathbb C\boldsymbol\Omega\), let \(\Delta_{\mathcal K}\) be the spectral infimum of \(H\) restricted to \(\mathcal K\ominus\mathbb C\boldsymbol\Omega\). This is a reducing subspace. Then
\[
 \Delta_{\mathcal K}=\lim_{t\to\infty}-\frac{\log(4\alpha(t))}{t}.      \tag{3}
\]
In fact \(\alpha(t)\le e^{-\Delta_{\mathcal K}t}/4\). Conversely every interval \([\Delta_{\mathcal K},\Delta_{\mathcal K}+\epsilon]\), \(\epsilon>0\), has a nonzero spectral projection there. By density, a bounded real surviving mark has a nonzero component in that projection. Translate and rescale into \([0,1]\). Its projected mass gives a constant \(c_\epsilon>0\) such that \(\alpha(t)\ge c_\epsilon e^{-(\Delta_{\mathcal K}+\epsilon)t}\) for every \(t>0\). This proves (3), also along any sequence tending to infinity. The limit in the regulator is taken first. The function \(\alpha\) is decreasing and log convex in this case, by (2), since each positive \(\Phi_t\) is a Laplace transform, and the supremum preserves the two-point inequalities.

There is a finite spectral version of the nontriviality test. For fixed \(0<\gamma<1\) let \(R_\gamma=1_{[\gamma,1)}(W^M)\) in the finite-regulator slice space and define
\[
 D_\gamma=\sup_{\substack{u\in\operatorname{ran}R_\gamma\ \mathrm{real}\\
                            \|u\|_2\le1}}\int |u|\Omega\,dx .
\]
This equals \(\sup_{|f|\le1,\ f\ \mathrm{real}}\|R_\gamma(f\Omega)\|_2\) by duality, using a sign for \(f\). For \(k=M\), (1) of YM-R150 and the zero-delay case give, uniformly for such tests, a vanishing error between centered covariance and \(\langle f\Omega,(W^M-P_o)f\Omega\rangle\) with \(P_o\) the finite leading projection. Use \(Z'\to1\). Thus
\[
 \gamma D_\gamma^2-o(1)\le4\alpha_M\le D_\gamma^2+\gamma+o(1).
\]
In particular the bounded sector is nontrivial exactly when some fixed band has \(\lim_{\mathcal U}D_\gamma>0\). This does not require passing a discontinuous spectral projection through the quotient. The weighted integral distinguishes a vector with appreciable overlap from one concentrated on events of vanishing probability.

## Not done / not checked

GAP: this is a conditional criterion. There is no positive lower bound for a particular calibrated Wilson family, and the optimization permits regulator-dependent events on the entire spatial volume. Equation (3) need not measure a local physical channel. The spectral infimum of the full auxiliary space is a different question.

## Resume here

Test two invalid replacements for the event optimization, namely a low-lying state with no overlap bound and large total variation of the pair law from independence. See YM-R150c.
